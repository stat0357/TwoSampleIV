# `tsiv_sum()` — two-sample IV estimation from summary statistics

`tsiv_sum()` applies the TwoSampleIV estimators and weak-instrument inference to supplied reduced-form and first-stage coefficient estimates and covariance matrices, without requiring individual-level data.

## Usage

```r
tsiv_sum(piy, Vhomy, Vhety, pix, Vhomx, Vhetx,
         exog, inst, full = TRUE, CUE = FALSE,  alpha = 0.05, CLR = FALSE,
         nY = NA_integer_, nX = NA_integer_,
         dependent = "Not supplied", vcov_info = NULL,
         clr_grid_points = 2001L,
         clr_tau_interp_tol = 0.01,
         clr_tau_max_points = 401L,
         alpha_F = 0.05, alpha_CS = NULL, tau_F = 0.10)
```

## Arguments

| Argument | Meaning |
|---|---|
| `piy` | Named reduced-form coefficient vector (including intercept and controls). |
| `pix` | First-stage coefficient matrix, with rows in the same order as `piy` and columns named for the endogenous variables. |
| `Vhomy`, `Vhety` | Homoskedastic and selected covariance matrices for the outcome reduced-form coefficients. |
| `Vhomx`, `Vhetx` | Homoskedastic and selected covariance matrices for first-stage coefficients; for multiple endogenous variables, use column-major coefficient ordering. |
| `exog` | Names of exogenous controls, or `""` if none. |
| `inst` | Names of excluded instruments, present in `names(piy)`. |
| `full` | Use the full specification for point estimation (default `TRUE`). |
| `CUE` | Request continuously updated estimation (default `FALSE`). |
| `homosk` | Use the supplied homoskedastic covariance matrices (default `FALSE`). |
| `alpha` | Legacy confidence-set significance level; overridden by `alpha_CS`. |
| `CLR` | Compute CLR confidence sets where applicable (default `FALSE`). |
| `nY`, `nX` | Optional sample sizes for reporting. |
| `dependent` | Optional outcome variable label. |
| `vcov_info` | Optional labels describing the supplied covariance estimators. |
| `clr_grid_points` | Beta-grid resolution for CLR inversion (default 2001). |
| `clr_tau_interp_tol` | Target conditional critical-value interpolation error (default 0.01). |
| `clr_tau_max_points` | Maximum conditional critical-value grid points (default 401). |
| `alpha_F` | Effective-F significance level (default 0.05). |
| `alpha_CS` | AR and CLR confidence-set significance level; defaults to `alpha` (normally 0.05). |
| `tau_F` | Generalized effective-F tolerance parameter (default 0.10). |

## Example

```r
library(TwoSampleIV)

piy <- c("(Intercept)" = 0.1, z1 = 0.3, z2 = 0.2)
pix <- matrix(c(0.05, 0.4, 0.25), ncol = 1,
              dimnames = list(names(piy), "x"))
Vy <- diag(c(0.04, 0.02, 0.02))
Vx <- diag(c(0.03, 0.02, 0.02))

fit <- tsiv_sum(piy, Vy, Vy, pix, Vx, Vx,
                exog = "", inst = c("z1", "z2"),
                full = FALSE, CLR = FALSE,
                alpha_F = 0.05, alpha_CS = 0.05,
                tau_F = 0.10)
summary(fit)
fit$ar_confint
```

This example uses illustrative summary statistics, not empirical estimates. For actual analysis, supply covariance matrices that match the coefficient ordering and estimation methods.

## Returned results and scope

Returns an object of class `tsiv` with applicable components such as `ts2sls`, `two_step`, `hansen`, `ar_confint`, and optionally `clr_confint` and `cue`. `summary()` and `print()` use the same output conventions as `tsiv()`.

For one endogenous variable, AR confidence sets are reported regardless of CUE. CLR sets require at least two instruments and `CLR=TRUE`. Exactly identified models omit redundant two-step, CUE, and overidentification results.

The `, ` option uses the supplied homoskedastic matrices; it does not impose equality of regressor moments across samples. CLR inversion uses a transformed full-line beta grid with analytical tail classification and may miss narrow components. See `?tsiv_sum` for the formal R help page.


## Summaries

Use `summary(result)` for the combined output (Hansen J is shown after two-step/CUE, not immediately after TS2SLS). Use `summary(result, method = "ts2sls")` for standalone TS2SLS/one-step results including Hansen J; `method = "two_step"` and `method = "cue"` select the other estimators when available.
