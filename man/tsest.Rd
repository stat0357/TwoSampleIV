\name{tsest}
\alias{tsest}
\title{Two-sample IV estimation from coefficients}
\usage{tsest(piy, Vhomy, Vhety, pix, Vhomx, Vhetx, indX)}
\arguments{
\item{piy,pix}{Reduced-form and first-stage coefficient arrays.}
\item{Vhomy,Vhety,Vhomx,Vhetx}{Coefficient covariance matrices.}
\item{indX}{Indices of endogenous coefficients in the augmented design.}
}
\description{Computes one-step and, where identified, efficient two-step estimators and overidentification diagnostics.}
\value{A list of estimator and diagnostic data frames.}
