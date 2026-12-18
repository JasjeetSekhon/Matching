test_that("Matchby maps matches back to the original rows after support trimming", {
  tr <- rep(c(0, 1), 5)
  x <- c(-1, 0, 0, 1, 1, 2, 2, 3, 3, 4)
  y <- x + 5 * tr
  fit <- Matchby(y, tr, x, by=rep(1, 10), ties=TRUE,
                 CommonSupport=TRUE, print.level=0)
  expect_equal(fit$index.treated, c(2, 4, 6, 8))
  expect_equal(fit$index.control, c(3, 5, 7, 9))
  expect_equal(fit$est, 5)
})
