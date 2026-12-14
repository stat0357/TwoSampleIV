\name{Fcalc}
\alias{Fcalc}
\title{First-stage F and generalised effective F diagnostics}
\usage{Fcalc(pix, Vhomy, Vhomx, Vhetx, kz, homosk = FALSE,
 alpha_F = 0.05, tau_F = 0.10)}
\arguments{
\item{pix}{First-stage coefficient matrix.}
\item{Vhomy,Vhomx,Vhetx}{Covariance matrices for the reduced form and first stage.}
\item{kz}{Number of excluded instruments.}
\item{homosk}{If TRUE, report only the conventional F statistic.}
\item{alpha_F}{Significance level for effective-F critical value.}
\item{tau_F}{Tolerance parameter for effective-F critical value.}
}
\description{Computes first-stage diagnostics for one endogenous variable.}
\value{A data frame of F statistics and, when applicable, critical value and settings.}
