suppressPackageStartupMessages(library(spatialreg))
# the analytical standard error of lambda should match the spread of the
# estimates over simulated samples with iid normal errors
lw <- spdep::nb2listw(spdep::cell2nb(10, 10, type="queen"))
n <- length(lw$neighbours)
lambda <- 0.4
set.seed(1)
x <- rnorm(n)
A <- solve(diag(n) - lambda * spdep::listw2mat(lw))
res <- replicate(200, {
  d <- data.frame(x=x, y=1 + x + c(A %*% rnorm(n)))
  fit <- GMerrorsar(y ~ x, data=d, listw=lw)
  c(fit$lambda, fit$lambda.se)
})
ratio <- mean(res[2,])/sd(res[1,])
expect_true(ratio > 0.75 && ratio < 1.25)
