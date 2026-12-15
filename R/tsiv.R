# Separate significance levels for the effective-F diagnostic and weak-IV sets.
.tsiv_validate_probability <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      !is.finite(x) || x <= 0 || x >= 1)
    stop(name, " must be a finite scalar strictly between 0 and 1.")
  invisible(x)
}

#' @export
Fcalc <- function(pix,Vhomy,Vhomx,Vhetx,kz,homosk=FALSE,
                  alpha_F=0.05, tau_F=0.10) {
  .tsiv_validate_probability(alpha_F, "alpha_F")
  .tsiv_validate_probability(tau_F, "tau_F")

  F <- as.numeric(crossprod(pix, solve(Vhomx, pix)) / kz)
  if (isTRUE(homosk)) return(data.frame(F_stat = F))


  F <- t(pix)%*%solve(Vhomx)%*%pix/kz
  F_rob <- t(pix)%*%solve(Vhetx)%*%pix/kz

  # Symmetrise covariance matrices before their spectral decomposition.
  Vhomy <- (as.matrix(Vhomy) + t(as.matrix(Vhomy))) / 2
  Vhetx <- (as.matrix(Vhetx) + t(as.matrix(Vhetx))) / 2
  Vhomx <- (as.matrix(Vhomx) + t(as.matrix(Vhomx))) / 2
  eigVhomy <- eigen(Vhomy, symmetric = TRUE)
  if (any(!is.finite(eigVhomy$values)) || any(eigVhomy$values <= 0))
    stop("Fcalc: Vhomy must be positive definite.")
  iVhomh <- eigVhomy$vectors %*%
    diag(1 / sqrt(eigVhomy$values), nrow = length(eigVhomy$values)) %*%
    t(eigVhomy$vectors)
  iVhomy <- solve(Vhomy)

  Vhethom <- iVhomh %*% Vhetx %*% iVhomh
  Vhethom <- (Vhethom + t(Vhethom)) / 2
  evalhet <- eigen(Vhethom, symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(evalhet)) || any(evalhet <= 0))
    stop("Fcalc: Vhetx must be positive definite (after symmetrisation).")
  tr_Vhethom <- sum(evalhet)
  F_geffhet <- (t(pix) %*% iVhomy %*% pix) / tr_Vhethom
  maxevalhet <- max(evalhet)
  minevalhet <- min(evalhet)

  B <- abs(1-2*minevalhet/tr_Vhethom)
  d <- B/tau_F
  k_eff <- tr_Vhethom^2*(1+2*d)/(sum(diag(t(Vhethom)%*%Vhethom))+2*d*tr_Vhethom*maxevalhet)
  cv_het <- qchisq(p=1-alpha_F,df=k_eff,ncp=k_eff*d)/k_eff

  resF <- data.frame(
    F_stat = as.numeric(F),
    rob_F_stat = as.numeric(F_rob),
    F_geff = as.numeric(F_geffhet),
    cv_F_geff = as.numeric(cv_het),
    alpha_F = alpha_F,
    tau_F = tau_F
  )

  return(resF)
}


# Full-line CLR inversion on 2001 beta-grid points; adaptive refinement
# below applies to the *conditional critical-value tau grid*, not beta.
.tsiv_clr_grid <- function(piy, pix, Vhety, Vhetx, alpha = 0.05,
                        AR_set = NULL, ngrid = 2001L,
                        nsim = 100000L, seed = 123L,
                        clr_tau_tol = 0.01, clr_tau_cap = 1e6,
                        clr_tau_interp_tol = 0.01, clr_tau_max_points = 401L) {
  py <- as.numeric(piy); px <- as.numeric(pix)
  k <- length(py)
  if (k < 2L || length(px) != k)
    stop('CLR requires one endogenous variable and at least two instruments.')
  Vy <- (as.matrix(Vhety) + t(as.matrix(Vhety)))/2
  Vx <- (as.matrix(Vhetx) + t(as.matrix(Vhetx)))/2
  iVy <- solve(Vy); iVx <- solve(Vx)
  had_seed <- exists('.Random.seed', envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) old_seed <- get('.Random.seed', envir=.GlobalEnv)
  on.exit({
    if (had_seed) assign('.Random.seed',old_seed,envir=.GlobalEnv)
    else if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE))
      rm('.Random.seed',envir=.GlobalEnv)
  },add=TRUE)
  set.seed(seed)
  S1 <- rchisq(nsim,1); Sk <- rchisq(nsim,k-1)
  cv_at <- function(tau) {
    z <- 0.5*(S1+Sk-tau+sqrt(pmax(0,(S1+Sk+tau)^2-4*Sk*tau)))
    as.numeric(quantile(z,1-alpha,names=FALSE))
  }
  # Conditional CLR critical values: at tau=0 the distribution is
  # chi-square(k), and as tau -> infinity it is chi-square(1).
  # Never assume that the asymptotic value is exact at finite tau.
  # Calibrate an optional large-tau shortcut using common random numbers:
  # compare simulated CLR and simulated S1 quantiles to avoid confusing
  # Monte Carlo quantile noise with finite-tau approximation error.
  cv_zero <- qchisq(1-alpha,k)
  cv_limit <- qchisq(1-alpha,1)
  sim_limit <- as.numeric(quantile(S1,1-alpha,names=FALSE))
  tau_max <- as.numeric(crossprod(py,iVy%*%py)+crossprod(px,iVx%*%px))
  if (!is.finite(tau_max) || tau_max < 0) stop('Invalid CLR tau bound.')
  if (!is.finite(clr_tau_tol) || clr_tau_tol <= 0 ||
      !is.finite(clr_tau_cap) || clr_tau_cap <= 0)
    stop('clr_tau_tol and clr_tau_cap must be finite and positive.')

  # Only seek a tail shortcut if the actual data require large tau values.
  # Require agreement at two successive geometrically spaced points.
  tail_start <- Inf
  if (tau_max > 20) {
    probes <- 20 * 2^(0:floor(log2(clr_tau_cap/20)))
    probes <- probes[is.finite(probes) & probes <= min(tau_max,clr_tau_cap)]
    if (length(probes) >= 2L) {
      close <- vapply(probes,function(tau)
        abs(cv_at(tau)-sim_limit) <= clr_tau_tol,logical(1))
      pairs <- which(close[-1L] & close[-length(close)])
      if (length(pairs)) tail_start <- probes[pairs[1L]+1L]
    }
  }
  grid_max <- min(tau_max,tail_start)
  # Accuracy-controlled tau grid. The required resolution can depend on
  # kz through curvature, rather than an arbitrary number of points per kz.
  # Common chi-square draws are used at every tau (including midpoints).
  # Refine on the square-root tau scale to concentrate near zero.
  if (!is.finite(clr_tau_interp_tol) || clr_tau_interp_tol <= 0 ||
      length(clr_tau_interp_tol) != 1L)
    stop('clr_tau_interp_tol must be a positive finite scalar.')
  if (length(clr_tau_max_points) != 1L ||
      !is.finite(clr_tau_max_points) ||
      clr_tau_max_points < 51L ||
      clr_tau_max_points != as.integer(clr_tau_max_points))
    stop('clr_tau_max_points must be an integer >= 51.')
  tau_grid <- unique(grid_max * seq(0,1,length.out=51L)^2)
  cv_grid <- vapply(tau_grid,cv_at,numeric(1))
  if (length(tau_grid) > 1L) {
    repeat {
      if (length(tau_grid) >= clr_tau_max_points) break
      mid <- (tau_grid[-length(tau_grid)] + tau_grid[-1L])/2
      actual <- vapply(mid,cv_at,numeric(1))
      interpolated <- (cv_grid[-length(cv_grid)] + cv_grid[-1L])/2
      err <- abs(actual - interpolated)
      idx <- which(err > clr_tau_interp_tol)
      if (!length(idx)) break
      remaining <- clr_tau_max_points - length(tau_grid)
      if (length(idx) > remaining)
        idx <- idx[order(err[idx],decreasing=TRUE)[seq_len(remaining)]]
      tau_grid <- c(tau_grid,mid[idx])
      cv_grid <- c(cv_grid,actual[idx])
      ord <- order(tau_grid)
      tau_grid <- tau_grid[ord]; cv_grid <- cv_grid[ord]
    }
  }
  cv_grid[1L] <- cv_zero
  # Suppress Monte Carlo nonmonotonicity, preserving the chi-square limit.
  cv_grid <- pmax(cv_limit,cummin(cv_grid))
  cv_interp <- approxfun(tau_grid,cv_grid,rule=2)
  cv_fun <- function(tau) {
    if (is.finite(tail_start) && tau >= tail_start) return(cv_limit)
    cv_interp(tau)
  }
  g <- function(b) {
    W <- Vy+b*b*Vx; r <- py-b*px
    ar <- as.numeric(crossprod(r,solve(W,r)))
    H <- b*b*iVy+iVx; h <- b*iVy%*%py+iVx%*%px
    pt <- as.numeric(solve(H,h))
    tau <- as.numeric(crossprod(pt,H%*%pt))
    wp <- solve(W,pt); den <- as.numeric(crossprod(pt,wp))
    lm <- if (den>0) as.numeric(crossprod(pt,solve(W,r)))^2/den else 0
    clr <- 0.5*(ar-tau+sqrt(max(0,(ar+tau)^2-4*(ar-lm)*tau)))
    clr-cv_fun(max(0,tau))
  }
  ar_inf <- as.numeric(crossprod(px,iVx%*%px))
  tau_inf <- as.numeric(crossprod(py,iVy%*%py))
  lm_den <- as.numeric(crossprod(py,iVx%*%py))
  lm_inf <- if (lm_den>0) as.numeric(crossprod(py,iVx%*%px))^2/lm_den else 0
  clr_inf <- 0.5*(ar_inf-tau_inf+sqrt(max(0,(ar_inf+tau_inf)^2-4*(ar_inf-lm_inf)*tau_inf)))
  ginf <- clr_inf-cv_fun(tau_inf)
  # Full-line grid in theta; beta = scale * tan(theta).
  # Include the analytical infinite limits rather than evaluating huge beta.
  if (length(ngrid) != 1L || !is.finite(ngrid) || ngrid < 21 || ngrid != as.integer(ngrid))
    stop('clr_grid_points must be an integer >= 21.')
  scale <- sqrt(max(1e-12,sum(diag(Vy))/sum(diag(Vx))))
  from_theta <- function(t) scale*tan(t)
  theta <- seq(-pi/2,pi/2,length.out=as.integer(ngrid))
  gtheta <- function(t) {
    if (t <= -pi/2 || t >= pi/2) return(ginf)
    g(from_theta(t))
  }
  vals <- vapply(theta,gtheta,numeric(1))
  roots <- numeric(0)
  for (j in seq_len(length(theta)-1L)) {
    if (is.finite(vals[j]) && abs(vals[j]) < 1e-9 && abs(theta[j]) < pi/2)
      roots <- c(roots,theta[j])
    if (is.finite(vals[j]) && is.finite(vals[j+1L]) && vals[j]*vals[j+1L] < 0) {
      a <- max(theta[j],-pi/2+1e-10)
      b <- min(theta[j+1L],pi/2-1e-10)
      if (a < b) {
        rr <- tryCatch(uniroot(gtheta,c(a,b),tol=1e-10)$root,
                       error=function(e) NA_real_)
        if (is.finite(rr)) roots <- c(roots,rr)
      }
    }
  }
  roots <- sort(roots[is.finite(roots)])
  if (length(roots)>1L) roots <- roots[c(TRUE,diff(roots)>1e-7)]
  edges <- c(-pi/2,roots,pi/2)
  intervals <- matrix(numeric(0),ncol=2)
  for (j in seq_len(length(edges)-1L)) {
    lo <- edges[j]; hi <- edges[j+1L]
    # The limit determines the status of both tails, except near equality.
    is_tail <- lo == -pi/2 || hi == pi/2
    accepted <- if (is_tail && abs(ginf)>1e-7) ginf < 0 else gtheta((lo+hi)/2) <= 0
    if (accepted) {
      lower <- if (lo == -pi/2) -Inf else from_theta(lo)
      upper <- if (hi == pi/2) Inf else from_theta(hi)
      intervals <- rbind(intervals,c(lower,upper))
    }
  }
  for (t0 in roots) {
    b <- from_theta(t0)
    if (gtheta(t0) <= 1e-7 && !any(b >= intervals[,1] & b <= intervals[,2]))
      intervals <- rbind(intervals,c(b,b))
  }
  if (nrow(intervals)) {
    intervals <- intervals[order(intervals[,1]),,drop=FALSE]
    merged <- intervals[1,,drop=FALSE]
    if (nrow(intervals)>1L) for (j in 2:nrow(intervals)) {
      if (intervals[j,1] <= merged[nrow(merged),2])
        merged[nrow(merged),2] <- max(merged[nrow(merged),2],intervals[j,2])
      else merged <- rbind(merged,intervals[j,,drop=FALSE])
    }
    intervals <- merged
  }
  data.frame(lower=intervals[,1],upper=intervals[,2])
}

#' CLR confidence sets using 2001-point full-line beta inversion.
#' The conditional critical-value tau grid is adaptively refined to
#' clr_tau_interp_tol (absolute chi-square critical-value units).

#' @export
clr_confset <- function(piy, pix, Vhety, Vhetx, alpha = 0.05,
                        AR_set = NULL, ngrid = 2001L,
                        nsim = 100000L, seed = 123L,
                        clr_tau_tol = 0.01, clr_tau_cap = 1e6,
                        clr_tau_interp_tol = 0.01,
                        clr_tau_max_points = 401L) {
  .tsiv_clr_grid(piy,pix,Vhety,Vhetx,alpha,AR_set=AR_set,
                 ngrid=ngrid,nsim=nsim,seed=seed,
                 clr_tau_tol=clr_tau_tol,clr_tau_cap=clr_tau_cap,
                 clr_tau_interp_tol=clr_tau_interp_tol,
                 clr_tau_max_points=clr_tau_max_points)
}

# AR confidence set for one endogenous regressor, independent of CUE.
# Uses the same generalized-eigenvalue construction as tscue().
.tsiv_ar_confset <- function(piy, pix, Vhety, Vhetx, alpha = 0.05) {
  py <- matrix(as.numeric(piy), ncol = 1L)
  px <- matrix(as.numeric(pix), ncol = 1L)
  kz <- nrow(py)
  if (nrow(px) != kz || ncol(as.matrix(pix)) != 1L)
    stop("AR confidence sets require one endogenous regressor.")
  Vy <- as.matrix(Vhety)
  Vx <- as.matrix(Vhetx)
  cv <- qchisq(1 - alpha, df = kz)
  zero <- matrix(0, kz, kz)
  zcol <- matrix(0, kz, 1L)
  D0 <- rbind(cbind(Vy, py), cbind(t(py), cv))
  D1 <- rbind(cbind(zero, -px), cbind(-t(px), 0))
  D2 <- rbind(cbind(Vx, zcol), cbind(t(zcol), 0))
  zbig <- matrix(0, kz + 1L, kz + 1L)
  A <- rbind(cbind(zbig, diag(kz + 1L)), cbind(D0, D1))
  B <- rbind(cbind(diag(kz + 1L), zbig), cbind(zbig, -D2))
  ev <- geigen::geigen(A, B, symmetric = FALSE)$values
  ev <- ev[is.finite(ev) & abs(Im(ev)) <= 1e-8 * (1 + abs(Re(ev)))]
  roots <- sort(Re(ev))
  if (length(roots) > 1L)
    roots <- roots[c(TRUE, diff(roots) > 1e-7 * (1 + abs(roots[-1L])))]
  ar <- function(b) {
    r <- py - b * px
    as.numeric(crossprod(r, solve(Vy + b*b*Vx, r)))
  }
  edges <- c(-Inf, roots, Inf)
  lim <- as.numeric(crossprod(px, solve(Vx, px)))
  intervals <- matrix(numeric(0), ncol = 2L)
  for (j in seq_len(length(edges) - 1L)) {
    lo <- edges[j]; hi <- edges[j + 1L]
    if (is.infinite(lo) || is.infinite(hi)) {
      accepted <- if (abs(lim - cv) > 1e-8 * max(1, cv)) lim < cv else {
        probe <- if (is.infinite(lo) && is.infinite(hi)) 0 else
          if (is.infinite(lo)) hi - max(1, abs(hi)) else lo + max(1, abs(lo))
        ar(probe) <= cv
      }
    } else {
      accepted <- ar(lo + (hi - lo)/2) <= cv
    }
    if (accepted) intervals <- rbind(intervals, c(lo, hi))
  }
  for (r in roots) {
    if (ar(r) <= cv * (1 + 1e-8) &&
        !any(r >= intervals[, 1L] & r <= intervals[, 2L]))
      intervals <- rbind(intervals, c(r, r))
  }
  if (nrow(intervals)) {
    intervals <- intervals[order(intervals[, 1L]), , drop = FALSE]
    merged <- intervals[1L, , drop = FALSE]
    if (nrow(intervals) > 1L) for (j in 2:nrow(intervals)) {
      if (intervals[j, 1L] <= merged[nrow(merged), 2L])
        merged[nrow(merged), 2L] <- max(merged[nrow(merged), 2L], intervals[j, 2L])
      else merged <- rbind(merged, intervals[j, , drop = FALSE])
    }
    intervals <- merged
  }
  data.frame(lower = intervals[, 1L], upper = intervals[, 2L])
}

tscue <- function(piy,Vhety,pix,Vhetx,bstart,alpha) {
  kz <- nrow(pix)
  kx <- ncol(pix)
  objective <- function(b) {
    kb <- kronecker(b,diag(kz))
    r <- piy - pix %*% b
    as.numeric(crossprod(r,solve(Vhety + t(kb) %*% Vhetx %*% kb,r)))
  }
  fit <- optim(par=bstart,fn=objective,method="BFGS")
  bcue <- fit$par
  kb <- kronecker(bcue,diag(kz))
  W <- solve(Vhety+t(kb)%*%Vhetx%*%kb)
  se <- sqrt(diag(solve(crossprod(pix,W%*%pix))))
  list(data.frame(Variable=colnames(pix),bcue=bcue,se_rob_cue=se),
       data.frame(Han_J_cue=fit$value,
                  p_val=pchisq(fit$value,df=kz-kx,lower.tail=FALSE)))
}

#' @export
tsest <- function(piy,Vhomy,Vhety,pix,Vhomx,Vhetx,indX) {

  kx <- dim(pix)[2]
  kz <- dim(pix)[1]

  dfs <- kz-kx

  W1 <- solve(Vhomy)

  c <- W1%*%pix
  den <- solve(t(c)%*%pix)
  num <- t(c)%*%piy
  bt1 <- den%*%num
  b1 <- bt1[indX]
  krbc <- kronecker(b1,c)
  krbi <- kronecker(b1,diag(kz))
  W2hom <- solve(Vhomy+t(krbi)%*%Vhomx%*%krbi)

  Varb1hom <- den%*%(t(c)%*%Vhomy%*%c+t(krbc)%*%Vhomx%*%krbc)%*%den
  Varb1het <- den%*%(t(c)%*%Vhety%*%c+t(krbc)%*%Vhetx%*%krbc)%*%den

  res_ts2sls <- data.frame(
    Variable = colnames(pix), ts2sls = bt1,
    se_hom = sqrt(diag(Varb1hom)), se_rob = sqrt(diag(Varb1het))
  )
  # Just identification: no efficiency gain from two-step weighting and
  # no overidentifying restrictions to test.
  if (dfs == 0L) return(list(res_ts2sls))

  W2het <- solve(Vhety+t(krbi)%*%Vhetx%*%krbi)
  c <- W2het%*%pix
  den <- solve(t(c)%*%pix)
  bt2 <- den%*%(t(c)%*%piy)
  Varb2 <- den
  Han <- t(piy-pix%*%bt2)%*%W2het%*%(piy-pix%*%bt2)
  pval_Han <- pchisq(Han,df=dfs,lower.tail=FALSE)
  res_twostep <- data.frame(Variable=colnames(pix),twostep=bt2,
                            se_rob_2s=sqrt(diag(Varb2)))
  resultsHan <- data.frame(Hansen_J=as.numeric(Han),p_val=as.numeric(pval_Han))
  output <- list(res_ts2sls,res_twostep,resultsHan)

  return(output)

}

#' @export
tsiv <- function(dfY,dfX,Y,X,exog,inst,Vhety_str="vcov(lmY)",Vhetx_str="vcov(lmX)",full=TRUE,CUE=FALSE,alpha=0.05, CLR=FALSE,
                 clr_grid_points=2001L,
                 clr_tau_interp_tol=0.01,clr_tau_max_points=401L,
                 alpha_F=0.05, alpha_CS=NULL, tau_F=0.10) {

  if (is.null(alpha_CS)) alpha_CS <- alpha
  .tsiv_validate_probability(alpha_CS, "alpha_CS")
  .tsiv_validate_probability(alpha_F, "alpha_F")
  .tsiv_validate_probability(tau_F, "tau_F")
  if (!is.logical(CLR) || length(CLR)!=1L || is.na(CLR))
    stop("CLR must be TRUE or FALSE.")
  if (length(exog)<2) {
    if ((exog != "")) {
      pred <- c(inst,exog)
    } else {
      pred <- inst
    }
  } else {
    pred <- c(inst,exog)
  }



  formulaY <- as.formula(paste(Y, "~", paste(pred, collapse = " + ")))

  formulaX <- as.formula(paste("cbind(",paste(X, collapse = ", "),
                               ") ~ ", paste(pred, collapse = " + "), sep = ""))


  lmY <- lm(formulaY, data = dfY)
  piy <- lmY$coefficients
  Vhomy <- vcov(lmY)
  Vhety <- eval(parse(text=Vhety_str))

  nY <- nobs(lmY)

  lmX <- lm(formulaX, data = dfX)
  pix <- as.matrix(lmX$coefficients)
  colnames(pix) = X
  Vhomx <- vcov(lmX)
  Vhetx <- eval(parse(text=Vhetx_str))

  nX <- nobs(lmX)
  resdat <- data.frame(
    Dep_Var = Y,
    nY = nY,
    nX = nX
  )

  overidentified <- length(inst) > length(X)
  do_cue <- isTRUE(CUE) && overidentified
  if (full==FALSE || do_cue || length(X)<2) {

    indZ <- which(names(piy)==inst[1])
    if (length(inst)>1){
      for (j in 2:length(inst)){
        indZ <- c(indZ,which(names(piy)==inst[j]))
      }
    }

    piysel <- piy[indZ]
    Vhomysel <- Vhomy[indZ,indZ,drop=FALSE]
    Vhetysel <- Vhety[indZ,indZ,drop=FALSE]

    k_var <- dim(pix)[1]
    k_x <- dim(pix)[2]

    selm <- indZ
    if (k_x>1) {
      for (j in 2:k_x){
        selm <- c(selm,indZ+(j-1)*k_var)
      }
    }
    pixsel <- as.matrix(pix[indZ,])
    colnames(pixsel) <- X
    Vhomxsel <- Vhomx[selm,selm,drop=FALSE]
    Vhetxsel <- Vhetx[selm,selm,drop=FALSE]

    if (length(X)<2) {
      resF <- Fcalc(pixsel,Vhomysel,Vhomxsel,Vhetxsel,
                    nrow(pixsel),
                    homosk=isTRUE(all.equal(unname(as.matrix(Vhety)), unname(as.matrix(Vhomy)), tolerance=1e-12)) &&
                           isTRUE(all.equal(unname(as.matrix(Vhetx)), unname(as.matrix(Vhomx)), tolerance=1e-12)),
                    alpha_F=alpha_F,tau_F=tau_F)
      ar_only <- .tsiv_ar_confset(piysel,pixsel,Vhetysel,Vhetxsel,alpha_CS)
      if (isTRUE(CLR) && nrow(pixsel)>=2L)
        clr_only <- clr_confset(piysel,pixsel,Vhetysel,Vhetxsel,alpha_CS,
                               AR_set=ar_only,ngrid=clr_grid_points,
                               clr_tau_interp_tol=clr_tau_interp_tol,
                               clr_tau_max_points=clr_tau_max_points)
    }
    if (do_cue)
      rescue <- tscue(piysel,Vhetysel,pixsel,Vhetxsel,rep(0,k_x),alpha_CS)
    if (full==FALSE) {
      res <- tsest(piysel,Vhomysel,Vhetysel,pixsel,Vhomxsel,Vhetxsel,1:k_x)
    }
  }
  if (full==TRUE){

    npred <- dim(pix)[1]
    Inp <- diag(npred)

    ss = 0

    if (length(exog)<2) {
      if (exog != ""){
        ss <- which(pred==exog[1])
      }
    } else {
      ss <- which(pred==exog[1])
    }

    if (ss>0){
      if (ss==1) {
        pix = cbind(Inp[,1:(length(exog)+1)],pix)
        colnames(pix) = c("Const", exog, X)
      } else {
        pix =cbind(Inp[,1],pix,Inp[,(npred-length(exog)+1):npred])
        colnames(pix) = c("Const", X, exog)
      }
    } else {
      pix =cbind(Inp[,1],pix)
      colnames(pix) = c("Const", X)
    }

    indX <- which(colnames(pix)==X[1])
    if (length(X)>1) {
      for (j in 2:length(X)){
        indX <- c(indX,which(colnames(pix)==X[j]))
      }
    }

    res <- tsest(piy,Vhomy,Vhety,pix,Vhomx,Vhetx,indX)
  }

  output <- res


  if (length(X) < 2) {
    output <- append(output,list(resF),after=0)
  }

  output <- append(output,list(resdat),after=0)

  if (do_cue) output <- append(output,rescue)
  if (length(X)==1L) {
    output <- append(output,list(ar_only))
    if (isTRUE(CLR) && length(inst)>=2L)
      output <- append(output,list(clr_only))
  }
  names(output) <- c(
    "sample", if (length(X)<2L) "first_stage",
    "ts2sls", if (overidentified) c("two_step","hansen"),
    if (do_cue) c("cue","cue_hansen"),
    if (length(X)==1L) "ar_confint",
    if (length(X)==1L && length(inst)>=2L && isTRUE(CLR)) "clr_confint"
  )
  class(output) <- c("tsiv", "list")
  attr(output, "call") <- match.call()
  attr(output, "dependent") <- Y
  attr(output, "endogenous") <- X
  attr(output, "instruments") <- inst
  attr(output, "alpha") <- alpha_CS
  attr(output, "alpha_F") <- alpha_F
  attr(output, "tau_F") <- tau_F
  attr(output, "homosk_covariance") <- isTRUE(all.equal(unname(as.matrix(Vhety)), unname(as.matrix(Vhomy)), tolerance=1e-12)) &&
    isTRUE(all.equal(unname(as.matrix(Vhetx)), unname(as.matrix(Vhomx)), tolerance=1e-12))
  attr(output, "vcov_info") <- list(
    outcome = .tsiv_vcov_label(Vhety_str),
    exposure = .tsiv_vcov_label(Vhetx_str))
  return(output)
}

# Identify the conventional homoskedastic covariance specification.
.tsiv_is_vcov <- function(expr) {
  compact <- gsub("[[:space:]]+", "", paste(expr, collapse = ""))
  compact %in% c("vcov", "Vhomy", "Vhomx") ||
    grepl("^(stats::)?vcov\\(", compact)
}

# Under homoskedasticity, display only the conventional first-stage F.
.tsiv_first_stage <- function(dat, homosk_covariance = FALSE) {
  if (is.null(dat) || !isTRUE(homosk_covariance)) return(dat)
  dat[, intersect(names(dat), "F_stat"), drop = FALSE]
}

# Describe the covariance estimators actually used in the two samples.
.tsiv_vcov_label <- function(expr) {
  expr <- paste(expr, collapse = "")
  compact <- gsub("[[:space:]]+", "", expr)
  if (grepl("^(stats::)?vcov\\(", compact) || compact %in% c("vcov", "Vhomy", "Vhomx"))
    return("Variance estimate valid under homoskedasticity")
  if (grepl("(^|::)vcovCL\\(", compact)) {
    cluster <- sub(".*cluster[[:space:]]*=[[:space:]]*([^,)]+).*", "\\1", expr)
    if (identical(cluster, expr)) return("Cluster-robust variance estimate")
    cluster <- trimws(cluster)
    cluster <- sub("^(dfY|dfX)\\$", "", cluster)
    return(paste0("Cluster-robust variance estimate (clustered by ", cluster, ")"))
  }
  if (grepl("(^|::)vcovHC\\(", compact)) return("Heteroskedasticity-robust variance estimate")
  paste0("Robust/custom covariance estimator: ", expr)
}

.tsiv_print_vcov <- function(info) {
  if (is.null(info)) return(invisible(NULL))
  cat("Outcome sample: ", info$outcome, "\n", sep = "")
  cat("Exposure sample: ", info$exposure, "\n", sep = "")
  invisible(NULL)
}

# Summary and printing methods for two-sample IV estimates.
# The z tests use a large-sample normal approximation, not lm's residual df.
.tsiv_coef_table <- function(dat, estimate, se) {
  if (is.null(dat) || !nrow(dat)) return(NULL)
  b <- as.numeric(dat[[estimate]])
  s <- as.numeric(dat[[se]])
  z <- b / s
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  tab <- cbind("Estimate" = b, "Std. Error" = s,
               "z value" = z, "Pr(>|z|)" = p)
  rownames(tab) <- as.character(dat$Variable)
  tab
}

#' @export
summary.tsiv <- function(object, method = c("all", "ts2sls", "two_step", "cue"), ...) {
  method <- match.arg(method)
  if (method == "all") {
    methods <- c("ts2sls", if (!is.null(object$two_step)) "two_step",
                 if (!is.null(object$cue)) "cue")
    ans <- list(call=attr(object,"call"), dependent=attr(object,"dependent"),
                sample=object$sample, first_stage=.tsiv_first_stage(object$first_stage, attr(object,"homosk_covariance")),
                vcov_info=attr(object,"vcov_info"),
                from_summary_stats=isTRUE(attr(object,"from_summary_stats")),
                tables=setNames(lapply(methods, function(m) summary(object, method=m)), methods),
                ar_confint=object$ar_confint, clr_confint=object$clr_confint, alpha=attr(object,"alpha"))
    class(ans) <- "summary.tsiv.all"
    return(ans)
  }
  if (method == "two_step" && is.null(object$two_step))
    stop("Two-step estimation is not applicable when kz = kx.")
  if (method == "cue" && is.null(object$cue))
    stop("CUE estimates were not requested; rerun tsiv(..., CUE = TRUE).")
  spec <- switch(method,
    ts2sls = list(data = object$ts2sls, b = "ts2sls", se = "se_rob"),
    two_step = list(data = object$two_step, b = "twostep", se = "se_rob_2s"),
    cue = list(data = object$cue, b = "bcue", se = "se_rob_cue"))
  ans <- list(call = attr(object, "call"), method = method,
              coefficients = .tsiv_coef_table(spec$data, spec$b, spec$se),
              sample = object$sample, first_stage = .tsiv_first_stage(object$first_stage, attr(object,"homosk_covariance")),
              vcov_info = attr(object,"vcov_info"),
              from_summary_stats = isTRUE(attr(object,"from_summary_stats")),
              hansen = if (method == "cue") object$cue_hansen else object$hansen,
              ar_confint = object$ar_confint, clr_confint = object$clr_confint,
              dependent = attr(object, "dependent"),
              endogenous = attr(object, "endogenous"))
  class(ans) <- "summary.tsiv"
  ans
}

# Print numerical estimates to exactly four decimal places without rounding stored results.
.tsiv_signif <- function(p) {
  out <- rep("", length(p))
  ok <- !is.na(p)
  out[ok & p <= 0.1] <- "."
  out[ok & p <= 0.05] <- "*"
  out[ok & p <= 0.01] <- "**"
  out[ok & p <= 0.001] <- "***"
  out
}

.tsiv_print_numeric <- function(dat, stars = FALSE) {
  if (is.null(dat)) return(invisible(NULL))
  if (!nrow(dat)) return(invisible(NULL))
  vals <- as.data.frame(dat, check.names = FALSE)
  for (nm in names(vals)) {
    if (is.numeric(vals[[nm]])) {
      vals[[nm]] <- ifelse(is.na(vals[[nm]]), "NA",
                           sprintf(if (nm %in% c("alpha_F", "tau_F")) "%.2f" else "%.4f", vals[[nm]]))
    }
  }
  if (stars) {
    pcol <- if ("Pr(>|z|)" %in% colnames(dat)) "Pr(>|z|)" else
      if ("p_val" %in% names(dat)) "p_val" else NULL
    if (!is.null(pcol)) vals[[" "]] <- .tsiv_signif(if (is.matrix(dat)) dat[, pcol] else dat[[pcol]])
  }
  print(vals, row.names = !is.null(rownames(dat)) &&
        !identical(rownames(dat), as.character(seq_len(nrow(dat)))),
        right = TRUE, quote = FALSE)
  invisible(NULL)
}

.tsiv_print_hansen <- function(dat) {
  .tsiv_print_numeric(dat, stars = TRUE)
}

#' @export
print.summary.tsiv <- function(x, digits = 4L,
                               signif.stars = getOption("show.signif.stars"), ...) {
  cat("\nTwo-sample instrumental variables estimation\n")
  cat("Dependent variable:", x$dependent, "\n")
  cat("Estimator:", switch(x$method, ts2sls = if (isTRUE(x$from_summary_stats)) "One-step" else "TS2SLS",
                             two_step = "Two-step efficient IV", cue = "CUE"), "\n\n")
  .tsiv_print_vcov(x$vcov_info)
  if (!is.null(x$vcov_info) &&
      all(grepl("valid under homoskedasticity", unlist(x$vcov_info), fixed = TRUE)))
    cat("Test statistics are valid under homoskedasticity only.\n")
  if (!is.null(x$first_stage)) {
    cat("\nFirst-stage diagnostics:\n")
    .tsiv_print_numeric(x$first_stage)
  }
  cat("\nCoefficients:\n")
  .tsiv_print_numeric(x$coefficients, stars = signif.stars)
  cat("\nObservations: outcome sample =", x$sample$nY,
      "; exposure sample =", x$sample$nX, "\n\n")
  if (!is.null(x$hansen)) {
    cat("\nOveridentification test (Hansen J):\n")
    .tsiv_print_hansen(x$hansen)
  }
  if (!is.null(x$ar_confint)) {
    cat("\nAnderson-Rubin confidence set:\n")
    .tsiv_print_numeric(x$ar_confint)
  }
  if (!is.null(x$clr_confint)) {
    cat("\nCLR confidence set:\n")
    if (nrow(x$clr_confint)) .tsiv_print_numeric(x$clr_confint)
    else cat("Empty confidence set\n")
  }
  if (isTRUE(signif.stars)) {
    cat("---\n")
    cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  }
  invisible(x)
}

#' @export
print.tsiv <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @export
coef.tsiv <- function(object, method = c("ts2sls", "two_step", "cue"), ...) {
  summary(object, method = match.arg(method))$coefficients[, "Estimate"]
}


#' @export
print.summary.tsiv.all <- function(x, digits=4L,
                                   signif.stars=getOption("show.signif.stars"), ...) {
  cat("\nTwo-sample instrumental variables estimation\n")
  cat("Dependent variable:", x$dependent, "\n")
  cat("Observations: outcome sample =", x$sample$nY,
      "; exposure sample =", x$sample$nX, "\n\n")
  .tsiv_print_vcov(x$vcov_info)
  if (!is.null(x$vcov_info) &&
      all(grepl("valid under homoskedasticity", unlist(x$vcov_info), fixed = TRUE)))
    cat("Test statistics are valid under homoskedasticity only.\n")
  if (!is.null(x$first_stage)) {
    cat("\nFirst-stage diagnostics:\n")
    .tsiv_print_numeric(x$first_stage)
  }
  for (m in names(x$tables)) {
    tab <- x$tables[[m]]
    cat("\n", switch(m, ts2sls=if (isTRUE(x$from_summary_stats)) "One-step" else "TS2SLS", two_step="Two-step efficient IV",
                       cue="CUE"), " coefficients:\n", sep="")
    .tsiv_print_numeric(tab$coefficients, stars=signif.stars)
    if (m != "ts2sls" && !is.null(tab$hansen)) {
      cat("\nOveridentification test (Hansen J):\n")
      .tsiv_print_hansen(tab$hansen)
    }
  }
  if (!is.null(x$ar_confint)) {
    cat("\nAnderson-Rubin ", 100*(1-x$alpha), "% confidence set:\n", sep="")
    if (nrow(x$ar_confint)) .tsiv_print_numeric(x$ar_confint)
    else cat("Empty confidence set\n")
  }
  if (!is.null(x$clr_confint)) {
    cat("\nCLR ", 100*(1-x$alpha), "% confidence set:\n", sep="")
    if (nrow(x$clr_confint)) .tsiv_print_numeric(x$clr_confint)
    else cat("Empty confidence set\n")
  }
  if (isTRUE(signif.stars)) {
    cat("---\n")
    cat("Signif. codes:  0 \'***\' 0.001 \'**\' 0.01 \'*\' 0.05 \'.\' 0.1 \' \' 1\n")
  }
  invisible(x)
}


#' Two-sample IV estimation from first-stage and reduced-form summary statistics.
#'
#' piy: reduced-form coefficient vector (including intercept and controls).
#' pix: first-stage coefficient matrix, rows aligned with piy, columns with X.
#' Covariance matrices must follow the corresponding coefficient ordering;
#' for multiple endogenous regressors, Vhomx/Vhetx use column-major ordering.
#' nY/nX and dependent are optional metadata, unavailable from six moments alone.
#' @export
tsiv_sum <- function(piy, Vhomy, Vhety, pix, Vhomx, Vhetx,
                     exog, inst, full = TRUE, CUE = FALSE,
                     alpha = 0.05, CLR = FALSE,
                     nY = NA_integer_, nX = NA_integer_,
                     dependent = 'Not supplied',
                     vcov_info = NULL,
                     clr_grid_points = 2001L,
                     clr_tau_interp_tol = 0.01,
                     clr_tau_max_points = 401L,
                     alpha_F = 0.05, alpha_CS = NULL, tau_F = 0.10) {
  if (is.null(alpha_CS)) alpha_CS <- alpha
  .tsiv_validate_probability(alpha_CS, "alpha_CS")
  .tsiv_validate_probability(alpha_F, "alpha_F")
  .tsiv_validate_probability(tau_F, "tau_F")
  piy_names <- names(piy)
  if (is.matrix(piy)) {
    if (ncol(piy) != 1L) stop('piy must be a coefficient vector or one-column matrix.')
    if (is.null(piy_names)) piy_names <- rownames(piy)
  }
  piy <- as.numeric(piy)
  if (is.null(piy_names) || anyNA(piy_names) || anyDuplicated(piy_names))
    stop('piy must have unique coefficient names, including the instruments.')
  names(piy) <- piy_names
  pix <- as.matrix(pix)
  if (!is.numeric(pix) || !is.numeric(piy)) stop('piy and pix must be numeric.')
  if (nrow(pix) != length(piy)) stop('pix must have one row for each element of piy.')
  if (is.null(rownames(pix))) rownames(pix) <- names(piy)
  if (!identical(rownames(pix), names(piy)))
    stop('rownames(pix) must match names(piy) in the same order.')
  X <- colnames(pix)
  if (is.null(X) || anyDuplicated(X)) stop('pix needs unique column names for the endogenous variables.')
  k_x <- ncol(pix)
  ncoef <- length(piy)
  kz <- length(inst)
  if (!kz || anyDuplicated(inst) || !all(inst %in% names(piy)))
    stop('inst must contain distinct coefficient names present in piy.')
  if (any(inst %in% X)) stop('Instrument names and endogenous regressor names must differ.')
  if (kz < k_x) stop('Number of excluded instruments must be at least the number of endogenous regressors.')
  if (length(exog) == 1L && identical(exog, '')) exog <- character(0)
  if (length(exog) && !all(exog %in% names(piy)))
    stop('All exog names must occur in piy.')
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop('alpha must be between 0 and 1.')
  validate_cov <- function(V, size, label) {
    V <- as.matrix(V)
    if (!is.numeric(V) || !identical(dim(V), c(size, size)))
      stop(label, ' must be a ', size, ' by ', size, ' numeric covariance matrix.')
    V
  }
  Vhomy <- validate_cov(Vhomy, ncoef, 'Vhomy')
  Vhety <- validate_cov(Vhety, ncoef, 'Vhety')
  Vhomx <- validate_cov(Vhomx, ncoef * k_x, 'Vhomx')
  Vhetx <- validate_cov(Vhetx, ncoef * k_x, 'Vhetx')
  if (!is.logical(CLR) || length(CLR)!=1L || is.na(CLR))
    stop("CLR must be TRUE or FALSE.")
  is_hom_y <- isTRUE(all.equal(unname(Vhety), unname(Vhomy), tolerance = 1e-12))
  is_hom_x <- isTRUE(all.equal(unname(Vhetx), unname(Vhomx), tolerance = 1e-12))
  homosk_covariance <- is_hom_y && is_hom_x
  if (is.null(vcov_info)) {
    vcov_info <- list(
      outcome = if (is_hom_y) 'Variance estimate valid under homoskedasticity'
                else 'User-supplied variance estimate (robustness unspecified)',
      exposure = if (is_hom_x) 'Variance estimate valid under homoskedasticity'
                 else 'User-supplied variance estimate (robustness unspecified)')
  }

  indZ <- match(inst, names(piy))
  piysel <- piy[indZ]
  Vhomysel <- Vhomy[indZ, indZ, drop = FALSE]
  Vhetysel <- Vhety[indZ, indZ, drop = FALSE]
  selm <- unlist(lapply(seq_len(k_x), function(j) indZ + (j - 1L) * ncoef), use.names = FALSE)
  pixsel <- pix[indZ, , drop = FALSE]
  Vhomxsel <- Vhomx[selm, selm, drop = FALSE]
  Vhetxsel <- Vhetx[selm, selm, drop = FALSE]

  if (k_x == 1L) {
    resF <- Fcalc(pixsel,Vhomysel,Vhomxsel,Vhetxsel,kz,
                  homosk=homosk_covariance,alpha_F=alpha_F,tau_F=tau_F)
    ar_only <- .tsiv_ar_confset(piysel,pixsel,Vhetysel,Vhetxsel,alpha_CS)
    if (isTRUE(CLR) && kz>=2L)
      clr_only <- clr_confset(piysel,pixsel,Vhetysel,Vhetxsel,alpha_CS,
                             AR_set=ar_only,ngrid=clr_grid_points,
                             clr_tau_interp_tol=clr_tau_interp_tol,
                             clr_tau_max_points=clr_tau_max_points)
  }
  overidentified <- kz > k_x
  do_cue <- isTRUE(CUE) && overidentified
  if (do_cue)
    rescue <- tscue(piysel,Vhetysel,pixsel,Vhetxsel,rep(0,k_x),alpha_CS)
  if (!isTRUE(full)) {
    res <- tsest(piysel, Vhomysel, Vhetysel, pixsel, Vhomxsel, Vhetxsel, seq_len(k_x))
  } else {
    # Match the full-model construction used by tsiv().
    Inp <- diag(ncoef)
    if (length(exog)) {
      ss <- match(exog[1], names(piy))
      if (ss == 1L) {
        pix_full <- cbind(Inp[, seq_len(length(exog) + 1L), drop = FALSE], pix)
        colnames(pix_full) <- c('Const', exog, X)
      } else {
        pix_full <- cbind(Inp[, 1, drop = FALSE], pix,
                          Inp[, (ncoef - length(exog) + 1L):ncoef, drop = FALSE])
        colnames(pix_full) <- c('Const', X, exog)
      }
    } else {
      pix_full <- cbind(Inp[, 1, drop = FALSE], pix)
      colnames(pix_full) <- c('Const', X)
    }
    indX <- match(X, colnames(pix_full))
    res <- tsest(piy, Vhomy, Vhety, pix_full, Vhomx, Vhetx, indX)
  }
  output <- res
  if (k_x == 1L) output <- append(output, list(resF), after = 0)
  output <- append(output, list(data.frame(Dep_Var = dependent, nY = nY, nX = nX)), after = 0)
  if (do_cue) output <- append(output,rescue)
  if (k_x==1L) {
    output <- append(output,list(ar_only))
    if (isTRUE(CLR) && kz>=2L) output <- append(output,list(clr_only))
  }
  names(output) <- c('sample',if (k_x==1L) 'first_stage',
                     'ts2sls',if (overidentified) c('two_step','hansen'),
                     if (do_cue) c('cue','cue_hansen'),
                     if (k_x==1L) 'ar_confint',
                     if (k_x==1L && kz>=2L && isTRUE(CLR)) 'clr_confint')
  class(output) <- c('tsiv', 'list')
  attr(output, 'call') <- match.call()
  attr(output, 'dependent') <- dependent
  attr(output, 'endogenous') <- X
  attr(output, 'instruments') <- inst
  attr(output, 'alpha') <- alpha_CS
  attr(output, 'alpha_F') <- alpha_F
  attr(output, 'tau_F') <- tau_F
  attr(output, 'homosk_covariance') <- homosk_covariance
  attr(output, 'vcov_info') <- vcov_info
  attr(output, 'from_summary_stats') <- TRUE
  output
}
