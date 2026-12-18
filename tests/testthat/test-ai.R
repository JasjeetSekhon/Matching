test_that("Skipped strata do not enter the Abadie-Imbens variance", {
  tr <- c(1, 1, 1, 0, 0, 0, 0, 1)
  x <- c(0, 1, 2, 0, 1, 2, 3, 1)
  y <- x + 5 * tr
  fit <- Matchby(y, tr, x, by=c(rep(1, 7), 2), ties=TRUE,
                 AI=TRUE, print.level=0)
  # All three treated observations have distinct controls and the same effect.
  expect_equal(fit$est, 5)
  expect_equal(fit$se, 0)
})
