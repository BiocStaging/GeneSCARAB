library(testthat)
library(GeneSCARAB)

test_that("circular_histogram runs without errors", {
  set.seed(2345)
  phases.list.sd.clean <- example_prep()
  expect_no_error(
    circular_histogram(phases.list.sd.clean,
                       color.palette = "Tam", nbins = 48
    )
  )
})
