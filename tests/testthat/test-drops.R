test_that("Matchby counts drops in the population targeted by the estimand", {
  tr <- c(1, 1, 1, 0, 0, 0, 0, 0)
  x <- c(0, 1, 2, 0, 1, 2, 3, 4)
  by <- c(rep(1, 7), 2)
  drops <- function(estimand) {
    fit <- Matchby(x + 5 * tr, tr, x, by, estimand=estimand,
                   ties=TRUE, print.level=0)
    fit$ndrops
  }
  expect_equal(drops("ATT"), 0)
  expect_equal(drops("ATC"), 1)
  expect_equal(drops("ATE"), 1)
})
