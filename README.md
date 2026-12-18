# TwoSampleIV

Two-sample instrumental variables estimation and weak-instrument inference in R.

## Installation

```r
install.packages("sandwich")
install.packages("geigen")
install.packages("pak")
pak::pak("stat0357/TwoSampleIV")
```

This installs `TwoSampleIV` from the `stat0357/TwoSampleIV` GitHub repository, including required dependencies. Please note that Rtools is needed for this to work.
Alternatively, download `tsiv.R` form the `R` folder, and include it in your R script with `source("tsiv.R")`.

## Main functions

- `tsiv()` — estimation from two separate data frames.
- `tsiv_sum()` — estimation from reduced-form/first-stage summary statistics.

```r
library(TwoSampleIV)
# Example with two instruments, independent samples, and robust HC1 covariances:
# result <- tsiv(dfY, dfX, Y="y", X="x", exog="",
#                inst=c("z1", "z2"),
#                Vhety_str="sandwich::vcovHC(lmY, type='HC1')",
#                Vhetx_str="sandwich::vcovHC(lmX, type='HC1')",
#                CLR=TRUE, alpha_CS=0.05, alpha_F=0.05, tau_F=0.10)
# summary(result)

# Example with two instruments, independent samples, homoskedastic covariances:
# result <- tsiv(dfY, dfX, Y="y", X="x", exog="",
#                inst=c("z1", "z2"))
# summary(result)

```

Default estimators are the two-sample two stage least squares (one-step) and two-step generalized minimum distance estimators. Default overidentification test statistic is Hansen J-test, and the Anderson-Rubin confidence set using an exact method is reported when there is a single endogenous variable.
Set `CUE=TRUE` for the CUE estimator and associated Hansen J-test statistic.

`CLR=FALSE` by default. CLR confidence sets are available for one endogenous variable with at least two instruments. 

The default covariance estimates are homoskedastic OLS covariance matrices `vcov(lmY)` and `vcov(lmX)`, they do not impose homogeneity across samples. To use robust covariance matrices, pass expressions through `Vhety_str` and `Vhetx_str`. Exactly identified specifications omit redundant two-step/CUE/overidentification output. 

For individual estimator results request for example `summary(result, method = "ts2sls")` to see those for TS2SLS alone.

The `replication` folder contains the R-scripts and data files for the replication of Marshall, J. (2019): “The anti-Democrat diploma: How high school education decreases support for the Democratic Party,” American Journal of Political Science, 63, 67–83", Table 2, as presented in Kasenally, Guan and Windmeijer (2026).


## Numerical method

The AR confidence set uses exact methods.
The CLR confidence set uses 2001 points over a transformed real line, with analytical limiting-statistic checks for unbounded tails. Conditional CLR critical values use an adaptively refined tau grid and the chi-square(1) strong-identification limit. Numerical inversion may miss narrow components; validate with denser grids when results are close to critical boundaries.


## Citation

Kasenally, F., R. Guan and F. Windmeijer, (2026), "Two-Sample IV: Efficient Estimation, Overidentification Testing, Weak-Instruments Tests and Inference", https://arxiv.org/abs/2606.20240
