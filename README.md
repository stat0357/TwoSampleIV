# TwoSampleIV

Two-sample instrumental variables estimation and weak-instrument inference in R.

**Status:** GitHub package candidate; numerical validation and review are needed before public release.

## Installation

```r
install.packages("geigen")
install.packages("remotes")
remotes::install_github("YOUR-USERNAME/TwoSampleIV")
```

Replace `YOUR-USERNAME` with your GitHub username after publishing the repository.

## Main functions

- `tsiv()` — estimation from two separate data frames.
- `tsiv_sum()` — estimation from reduced-form/first-stage summary statistics.
- `Fcalc()` — first-stage and generalised effective F diagnostics.
- `clr_confset()` — numerical CLR inversion.

```r
library(TwoSampleIV)
# Example with two instruments, independent samples, and robust HC1 covariances:
# install.packages("sandwich")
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

## Before publication

1. Replace the placeholder author and maintainer in `DESCRIPTION` and `LICENSE`.
2. Choose and confirm the package name and copyright/license.
3. Run `R CMD check --as-cran` in a clean environment and verify coverage and confidence-set endpoints against reference calculations.
4. Add a real GitHub repository URL, issues URL, and citation information.
5. Review the security implications of `Vhety_str`/`Vhetx_str`, which are evaluated as R expressions.

## Citation

Please cite the methodological articles relevant to the estimators and weak-IV tests. Add your own paper and DOI to `inst/CITATION` before publication if appropriate.

The default covariance estimates are `vcov(lmY)` and `vcov(lmX)`. To use robust covariance matrices, pass expressions through `Vhety_str` and `Vhetx_str`.

In `summary(result)`, Hansen J is displayed with two-step/CUE results; request `summary(result, method = "ts2sls")` to see it with TS2SLS alone.
