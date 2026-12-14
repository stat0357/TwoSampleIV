# TwoSampleIV

Two-sample instrumental variables estimation and weak-instrument inference in R.


## Installation

```r
install.packages("geigen")
install.packages("sandwich")
install.packages("remotes")
remotes::install_github("stat0357/TwoSampleIV")
```

## Main functions

- `tsiv()` — estimation from two separate data frames.
- `tsiv_sum()` — estimation from reduced-form/first-stage summary statistics.

```r
library(TwoSampleIV)
# Example with two instruments, independent samples, and robust HC1 covariances:
#
# result <- tsiv(dfY, dfX, Y="y", X="x", exog="",
#                inst=c("z1", "z2"),
#                Vhety_str="sandwich::vcovHC(lmY, type='HC1')",
#                Vhetx_str="sandwich::vcovHC(lmX, type='HC1')",
#                CLR=TRUE, alpha_F=0.05, alpha_CS=0.05, tau_F=0.10)
# summary(result)
```

`CLR=FALSE` by default. The AR confidence set is reported for a single endogenous variable. CLR confidence sets are available for one endogenous variable with at least two instruments. `homosk=TRUE` uses separate homoskedastic OLS covariance matrices; it **does not** impose homogeneity across samples. Exactly identified specifications omit redundant two-step/CUE/overidentification output.

## Numerical method

The CLR confidence set uses 2001 points over a transformed real line, with analytical limiting-statistic checks for unbounded tails. Conditional CLR critical values use an adaptively refined tau grid and the chi-square(1) strong-identification limit. Numerical inversion may miss narrow components; validate with denser grids when results are close to critical boundaries.


## Citation

Kasenally, F., R. Guan and F. Windmeijer,  "Two-Sample IV: Efficient Two-Step Estimation and Tests for Overidentification and Weak-Instruments", https://arxiv.org/abs/2606.20240