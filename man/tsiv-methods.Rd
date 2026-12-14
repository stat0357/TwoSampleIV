\name{tsiv-methods}
\alias{summary.tsiv}
\alias{print.tsiv}
\alias{print.summary.tsiv}
\alias{print.summary.tsiv.all}
\alias{coef.tsiv}
\title{Methods for two-sample IV results}
\usage{\method{summary}{tsiv}(object, method = c("all", "ts2sls", "two_step", "cue"), ...)
\method{print}{tsiv}(x, ...)
\method{print}{summary.tsiv}(x, digits = 4L, signif.stars = getOption("show.signif.stars"), ...)
\method{print}{summary.tsiv.all}(x, digits = 4L, signif.stars = getOption("show.signif.stars"), ...)
\method{coef}{tsiv}(object, method = c("ts2sls", "two_step", "cue"), ...)}
\arguments{
\item{object,x}{An object returned by \code{tsiv} or \code{tsiv_sum}, or its summary.}
\item{method}{Estimator to summarize.}
\item{digits}{Printed digits (the implementation formats to four decimal places).}
\item{signif.stars}{Show significance markers.}
\item{...}{Further arguments.}
}
\description{Print, summarize, and extract coefficients from two-sample IV results.}
