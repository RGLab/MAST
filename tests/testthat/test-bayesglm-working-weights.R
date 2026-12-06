## Regression tests for issue #110: working weights of the t prior were not
## updated across EM generations inside .bayesglm.fit.loop.updateState().
##
## Two deviations from arm::bayesglm.fit (v1.10-1, the version MAST vendored
## from) had crept in together:
##   1. the pseudo-observation weights used the constant priors$scale instead
##      of the EM-updated state$prior.sd, and
##   2. the EM update chained the previous iteration's state$prior.sd instead
##      of the fixed priors$scale (a self-referential recursion; combining it
##      with (1) fixed leaves the algorithm oscillating).
##
## The reference coefficients below were produced with CRAN arm 1.10-1
## (R/bayesglm.R: w.star <- c(w, sqrt(dispersion)/prior.sd) and the
## EM step prior.sd <- sqrt(((coefs - prior.mean)^2 + diag(V) * dispersion +
## prior.df * prior.scale^2)/(1 + prior.df))) on this exact seeded data;
## the corrected .bayesglm.fit matches them to < 1e-8 and converges in the
## same 9 iterations.

test_that(".bayesglm.fit updates t-prior working weights across EM generations (#110)", {
  set.seed(42)
  n <- 200L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- rbinom(n, 1L, plogis(0.3 + 1.2 * x1 - 2.5 * x2))
  X <- cbind(`(Intercept)` = 1, x1 = x1, x2 = x2)

  fit <- MAST:::.bayesglm.fit(x = X, y = y, family = binomial(),
                              prior.mean = 0, prior.scale = 2.5, prior.df = 1)
  expect_true(fit$converged)
  expect_equal(unname(fit$coef),
               c(0.1458804666, 1.5049559662, -2.4253187400),
               tolerance = 1e-6)
})

test_that(".bayesglm.fit is unaffected for normal (prior.df = Inf) priors", {
  set.seed(42)
  n <- 200L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- rbinom(n, 1L, plogis(0.3 + 1.2 * x1 - 2.5 * x2))
  X <- cbind(`(Intercept)` = 1, x1 = x1, x2 = x2)

  ## prior.df = Inf (for the intercept as well, whose prior.df defaults to 1)
  ## skips the EM update of prior.sd entirely, so the corrected lines reduce
  ## to the old behavior; pinned as a smoke test.
  fit <- MAST:::.bayesglm.fit(x = X, y = y, family = binomial(),
                              prior.mean = 0, prior.scale = 2.5,
                              prior.df = Inf, prior.df.for.intercept = Inf)
  expect_true(fit$converged)
  expect_equal(unname(fit$coef),
               c(0.14197936, 1.45895043, -2.32376476),
               tolerance = 1e-6)
})
