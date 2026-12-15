# `tsiv()` — two-sample IV estimation from individual-level data

`tsiv()` estimates a two-sample instrumental-variables model from independent outcome and exposure samples. It reports TS2SLS estimates, first-stage diagnostics, and (where applicable) efficient two-step estimation, Hansen overidentification tests, AR confidence sets, optional CUE, and optional CLR confidence sets.

## Usage

```r
tsiv(dfY, dfX, Y, X, exog, inst, Vhety_str, Vhetx_str,
     full = TRUE, CUE = FALSE,  alpha = 0.05,
     CLR = FALSE, clr_grid_points = 2001L,
     clr_tau_interp_tol = 0.01, clr_tau_max_points = 401L,
     alpha_F = 0.05, alpha_CS = NULL, tau_F = 0.10)
```

## Arguments

| Argument | Meaning |
|---|---|
| `dfY`, `dfX` | Outcome and exposure sample data frames. |
| `Y` | Outcome variable name (character string). |
| `X` | Character vector of endogenous regressor names. |
| `exog` | Exogenous control names; use `""` if none. |
| `inst` | Character vector of excluded instrument names. |
| `Vhety_str`, `Vhetx_str` | R expressions as strings for coefficient covariance matrices, evaluated in the function (for example, `"sandwich::vcovHC(lmY, type='HC1')"`). |
| `full` | Use the full specification for point estimation (default `TRUE`). |
| `CUE` | Request continuously updated estimation (default `FALSE`). |
| `homosk` | Use homoskedastic OLS covariance estimates (default `FALSE`). Does **not** impose equal instrument moments across samples. |
| `alpha` | Legacy significance level for confidence sets; overridden by `alpha_CS` when supplied. |
| `CLR` | Compute CLR confidence sets when eligible (default `FALSE`). |
| `clr_grid_points` | Number of transformed full-line beta-grid points for CLR inversion (default 2001). |
| `clr_tau_interp_tol` | Target absolute interpolation error for the simulated conditional critical-value grid (default 0.01). |
| `clr_tau_max_points` | Maximum conditional critical-value grid points (default 401). |
| `alpha_F` | Significance level for the generalized effective-F critical value (default 0.05). |
| `alpha_CS` | Significance level shared by AR and CLR sets; defaults to `alpha` (normally 0.05). |
| `tau_F` | Tolerance parameter for the generalized effective-F critical value (default 0.10). Not the CLR rank-statistic grid. |

## Example

```r
library(TwoSampleIV)
# install.packages("sandwich")
fit <- tsiv(dfY, dfX,
            Y = "y", X = "x", exog = "",
            inst = c("z1", "z2"),
            Vhety_str = "sandwich::vcovHC(lmY, type='HC1')",
            Vhetx_str = "sandwich::vcovHC(lmX, type='HC1')",
            CLR = TRUE, alpha_F = 0.05,
            alpha_CS = 0.05, tau_F = 0.10)
summary(fit)
fit$ar_confint
fit$clr_confint
```

The example assumes `dfY` and `dfX` are already defined and contain the named variables.

## Returned results

The function returns an object of class `tsiv`. Depending on identification and options, components include `sample`, `first_stage`, `ts2sls`, `two_step`, `hansen`, `cue`, `cue_hansen`, `ar_confint`, and `clr_confint`. The effective-F output includes its critical value and the selected `alpha_F` and `tau_F` when applicable. Use `summary(fit)` to display results.

For a single endogenous variable, AR confidence sets are computed regardless of `CUE`. CLR is available with at least two instruments and `CLR=TRUE`; for one instrument, CLR equals AR and is not separately reported. Exactly identified specifications omit unnecessary two-step, CUE, and overidentification calculations.

## Numerical and statistical notes

CLR inversion uses 2001 transformed full-line beta-grid points by default and an adaptively refined grid for conditional critical values. Analytical limiting statistics determine the status of unbounded tails. Finite grids can miss narrow confidence-set components. The package does not implement the homogeneity-restricted Inoue–Solon benchmark TSCLR method. See the R help page `?tsiv` for package reference documentation.


## Summaries

Use `summary(result)` for the combined output (Hansen J is shown after two-step/CUE, not immediately after TS2SLS). Use `summary(result, method = "ts2sls")` for standalone TS2SLS/one-step results including Hansen J; `method = "two_step"` and `method = "cue"` select the other estimators when available.
