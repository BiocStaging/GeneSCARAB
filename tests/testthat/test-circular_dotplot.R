library(testthat)
library(GeneSCARAB)

test_that("circular_dotplot runs without errors", {
  set.seed(2345)
  phases.list.sd.clean <- example_prep()
    expect_no_error(
        circular_dotplot(phases.list.sd.clean, color.palette = "Tam")
    )
})
