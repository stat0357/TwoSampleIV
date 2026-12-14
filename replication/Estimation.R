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
if (!requireNamespace("TwoSampleIV", quietly = TRUE)) {
  suppressMessages(
    pak::pkg_install("stat0357/TwoSampleIV",
                     ask = FALSE)
  )
}

# Load package
library(TwoSampleIV)




Y1 <- "dem_all"
Y2 <- "presdem_intend_all"
Y3 <- "presdem_all" #voted democrat in last election

X <- "schooling"

inst <- c("csl_16","csl_g17")
exog <- grep("yearat14_|surveyyear_|state_|trend_", names(dfY), value =TRUE)

dfY <- read_dta("NAES data.dta")

dfX <- read_dta("ACS data.dta")

Vhety_str = 'vcovCL(lmY,cluster=dfY$state,type="HC1",cadjust=TRUE)'

Vhetx_str = 'vcovCL(lmX,cluster=dfX$state,type="HC1",cadjust=TRUE)'



results1 <- tsiv(dfY,dfX,Y1,X,exog,inst,Vhety_str,Vhetx_str,full=FALSE,CUE=TRUE)
summary(results1)


results3 <- tsiv(dfY,dfX,Y3,X,exog,inst,Vhety_str,Vhetx_str,full=FALSE,CUE=TRUE)
summary(results3)



exog <- exog[!exog %in% c("surveyyear_2","surveyyear_5","yearat14_3","yearat14_4")]

dfY <- subset(dfY, yearat14_3==0 & yearat14_4==0)

dfX <- subset(dfX, surveyyear_2==0 & surveyyear_5==0 & yearat14_3==0 & yearat14_4==0)

results2 <- tsiv(dfY,dfX,Y2,X,exog,inst,Vhety_str,Vhetx_str,full=FALSE,CUE=TRUE)
summary(results2)

