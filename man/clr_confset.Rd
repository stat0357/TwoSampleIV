\name{clr_confset}
\alias{clr_confset}
\title{Numerical conditional likelihood ratio confidence sets}
\usage{clr_confset(piy, pix, Vhety, Vhetx, alpha = 0.05,
 AR_set = NULL, ngrid = 2001L, nsim = 100000L, seed = 123L,
 clr_tau_tol = 0.01, clr_tau_cap = 1e6,
 clr_tau_interp_tol = 0.01, clr_tau_max_points = 401L)}
\arguments{
\item{piy,pix}{Outcome reduced-form and first-stage instrument coefficient vectors.}
\item{Vhety,Vhetx}{Their covariance matrices.}
\item{alpha}{Test significance level.}
\item{AR_set}{Optional AR confidence set; inversion still searches the full real line.}
\item{ngrid}{Number of parameter grid points.}
\item{nsim}{Number of chi-square simulation draws for conditional critical values.}
\item{seed}{Seed used for reproducible simulation (the previous RNG state is restored).}
\item{clr_tau_tol}{Large-tau convergence tolerance.}
\item{clr_tau_cap}{Maximum tau considered for convergence checks.}
\item{clr_tau_interp_tol}{Interpolation error tolerance.}
\item{clr_tau_max_points}{Maximum tau grid points.}
}
\description{Inverts the CLR test over a transformed full-line grid and classifies infinite tails analytically.}
\value{A data frame with columns \code{lower} and \code{upper}.}
\details{Numerical inversion can miss narrow disconnected components.}
