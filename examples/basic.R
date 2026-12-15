library(TwoSampleIV)
set.seed(123)
n <- 250
z1 <- rnorm(n); z2 <- rnorm(n)
dfY <- data.frame(y = 0.4*z1 + 0.15*z2 + rnorm(n), z1=z1, z2=z2)
dfX <- data.frame(x = 0.8*z1 + 0.3*z2 + rnorm(n), z1=z1, z2=z2)
fit <- tsiv(dfY,dfX,Y="y",X="x",exog="",inst=c("z1","z2"),
            Vhety_str="vcov(lmY)",Vhetx_str="vcov(lmX)", CLR=FALSE)
print(summary(fit))
