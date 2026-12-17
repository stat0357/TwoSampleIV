rm(list = ls())

# Required packages
packages <- c("sandwich", "haven", "geigen", "pak")

# Install missing packages
missing <- packages[!vapply(packages, requireNamespace,
                            logical(1), quietly = TRUE)]

if (length(missing) > 0) {
  install.packages(missing)
}

# Load packages
invisible(lapply(packages[1:3], library, character.only = TRUE))

# Install TwoSampleIV if needed
# This needs installation of Rtools
# Alternatively, copy tsiv.R in the R folder to your local directory, and include it with source("tsiv.R")
if (!requireNamespace("TwoSampleIV", quietly = TRUE)) {
  pak::pak("stat0357/TwoSampleIV")
}

# Load package
library(TwoSampleIV)

dfY <- read_dta("NAES data.dta")

Y <- "dem_all"
X <- "schooling"

inst <- c("csl_16","csl_g17")
exog <- grep("yearat14_|surveyyear_|state_|trend_", names(dfY), value =TRUE)

Vhety_str = 'vcovCL(probY,cluster=dfY$state,type="HC1",cadjust=TRUE)'
Vhetx_str = 'vcovCL(lmX,cluster=dfX$state,type="HC1",cadjust=TRUE)'

pred = c(inst,exog)

formulaY <- as.formula(paste(Y, "~", paste(pred, collapse = " + ")))

formulaX <- as.formula(paste("cbind(",paste(X, collapse = ", "),
                             ") ~ ", paste(pred, collapse = " + "), sep = ""))

probY <- glm(formulaY, data = dfY, family = binomial(link="probit"))
piy <- as.matrix(probY$coefficients)
colnames(piy) = Y
Vhomy <- vcov(probY)
Vhety <- eval(parse(text=Vhety_str))
nY <- nobs(probY)

rm(dfY)

dfX <- read_dta("ACS data.dta")

lmX <- lm(formulaX, data = dfX)
pix <- as.matrix(lmX$coefficients)
colnames(pix) = X
Vhomx <- vcov(lmX)
Vhetx <- eval(parse(text=Vhetx_str))
nX <- nobs(lmX)

rm(dfX)

results <- tsiv_sum(piy, Vhomy, Vhety, pix, Vhomx, Vhetx,
                     exog, inst, full=FALSE, CUE=TRUE,CLR=TRUE,
                     nY=nY, nX=nX, dependent=Y,
                     vcov_info=list(
                       outcome='Cluster-robust variance estimate (clustered by state)',
                       exposure='Cluster-robust variance estimate (clustered by state)'))
summary(results)
