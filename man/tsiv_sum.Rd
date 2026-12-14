\name{tsiv_sum}
\alias{tsiv_sum}
\title{Two-sample IV from summary statistics}
\usage{tsiv_sum(piy, Vhomy, Vhety, pix, Vhomx, Vhetx,
 exog, inst, full = TRUE, CUE = FALSE, homosk = FALSE,
 alpha = 0.05, CLR = FALSE, nY = NA_integer_, nX = NA_integer_,
 dependent = "Not supplied", vcov_info = NULL,
 clr_grid_points = 2001L, clr_tau_interp_tol = 0.01,
 clr_tau_max_points = 401L, alpha_F = 0.05,
 alpha_CS = NULL, tau_F = 0.10)}
\arguments{
\item{piy,pix}{Reduced-form coefficient vector and first-stage coefficient matrix, with matching row names.}
\item{Vhomy,Vhety,Vhomx,Vhetx}{Homoskedastic and selected covariance matrices.}
\item{exog,inst}{Exogenous controls and excluded instruments.}
\item{full,CUE,homosk,alpha,CLR,clr_grid_points,clr_tau_interp_tol,clr_tau_max_points,alpha_F,alpha_CS,tau_F}{Same meaning as in \code{tsiv}.}
\item{nY,nX}{Sample sizes, if available.}
\item{dependent}{Outcome variable label.}
\item{vcov_info}{Optional labels describing covariance estimators.}
}
\description{Estimates two-sample IV models from supplied reduced-form and first-stage coefficients and covariance matrices.}
\value{An object of class \code{tsiv}.}
