\name{tsiv}
\alias{tsiv}
\title{Two-sample instrumental variables estimation}
\usage{tsiv(dfY, dfX, Y, X, exog, inst, Vhety_str, Vhetx_str,
  full = TRUE, CUE = FALSE, homosk = FALSE, alpha = 0.05,
  CLR = FALSE, clr_grid_points = 2001L,
  clr_tau_interp_tol = 0.01, clr_tau_max_points = 401L,
  alpha_F = 0.05, alpha_CS = NULL, tau_F = 0.10)}
\arguments{
\item{dfY,dfX}{Outcome and exposure sample data frames.}
\item{Y,X}{Outcome variable name and vector of endogenous variable names.}
\item{exog,inst}{Exogenous control names (use \code{\"\"} if none) and excluded instrument names.}
\item{Vhety_str,Vhetx_str}{R expressions, evaluated inside the function, for the coefficient covariance matrices; e.g. \code{\"sandwich::vcovHC(lmY, type='HC1')\"}.}
\item{full}{Whether to use the full specification for point estimation.}
\item{CUE}{Whether to compute the continuously updated estimator.}
\item{homosk}{If TRUE, use OLS homoskedastic covariance estimates.}
\item{alpha}{Legacy confidence-set significance level, overridden by \code{alpha_CS}.}
\item{CLR}{If TRUE, calculate CLR confidence sets for one endogenous variable and at least two instruments.}
\item{clr_grid_points}{Number of transformed full-line parameter grid points (default 2001).}
\item{clr_tau_interp_tol}{Maximum targeted interpolation error for simulated CLR critical values.}
\item{clr_tau_max_points}{Maximum number of conditional critical-value grid points.}
\item{alpha_F}{Significance level for the effective-F critical value (default 0.05).}
\item{alpha_CS}{Significance level shared by AR and CLR confidence sets (default 0.05).}
\item{tau_F}{Tolerance parameter for the generalised effective-F critical value (default 0.10).}
}
\description{Estimates two-sample instrumental variables models and provides weak-instrument confidence sets and diagnostics.}
\value{An object of class \code{tsiv} containing estimators, diagnostics, and confidence sets as applicable.}
\details{CLR confidence sets use a numerical grid and may miss narrow components. The \code{homosk} option does not impose equality of regressor moments across samples. The package does not implement benchmark TSCLR or Inoue-Solon homogeneity corrections.}
\examples{\dontrun{
# See examples/basic.R for a reproducible example.
}}
