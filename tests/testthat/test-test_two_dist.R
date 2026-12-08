library(testthat)
library(GeneSCARAB)
library(circular)

test_that("test_two_dist returns a data.frame with two columns", {
  set.seed(2345)
  comp_lists <- example_prep(comparison = TRUE)
  phases.list.ld.clean <- comp_lists[["list_ld"]]
  phases.list.sd.clean <- comp_lists[["list_sd"]]
    diff_distributed_gos <- test_two_dist(
        phases.list.ld.clean, phases.list.sd.clean
    )
    expect_type(diff_distributed_gos, "list")
})

test_that("different lengths of input lists produce an error", {
    expect_error(
        test_two_dist(
            list(
                A = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3)),
                B = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3))
            ),
            list(A = data.frame(names = paste0(
                "gene", c("A", "B", "C")
            ), phase = rep(0, 3)))
        ),
        "Length of lists differ"
    )
})

test_that("column names of data frames are names and phase", {
    expect_error(
        test_two_dist(
            list(
                A = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3)),
                B = data.frame(ids = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3))
            ),
            list(A = data.frame(names = paste0(
                "gene", c("A", "B", "C")
            ), phase = rep(0, 3)))
        ),
        "Length of lists differ"
    )
})

test_that("different names or order of input lists produce a warning", {
    expect_warning(
        test_two_dist(
            list(
                A = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3)),
                B = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3))
            ),
            list(
                C = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3)),
                D = data.frame(names = paste0(
                    "gene", c("A", "B", "C")
                ), phase = rep(0, 3))
            )
        ),
        "Set names do not match"
    )
})

test_that("results are the expected based on two predefined von Mises
distributions of known means and concentration parameters. Check if differences
          in mean and variance trigger significant results", {
  set.seed(123)
  hours_1 <- rvonmises(
    n = 100, mu = circular(12, units = "hours", template = "clock24"),
    kappa = 2)
  hours_2 <- rvonmises(
    n = 100, mu = circular(8, units = "hours", template = "clock24"),
    kappa = 2)
  hours_3 <- rvonmises(
    n = 100, mu = circular(12, units = "hours", template = "clock24"),
    kappa = 4)
  hours_4 <- rvonmises(
    n = 100, mu = circular(12, units = "hours", template = "clock24"),
    kappa = 2)
  hours_5 <- rvonmises(
    n = 100, mu = circular(4, units = "hours", template = "clock24"),
    kappa = 2)
  hours_6 <- rvonmises(
    n = 100, mu = circular(12, units = "hours", template = "clock24"),
    kappa = 1)
  
  list_1 <- list(
    A = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_1),
    B = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_2),
    C = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_3)
  )
  list_2 <- list(
    A = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_4),
    B = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_5),
    C = data.frame(names = paste0("sample",seq_len(100)),
                   phase = hours_6)
  )
  
  comp_results <- test_two_dist(list_1, list_2)
  
  expect_gt(comp_results["A","p_value"], 0.05)
  expect_gt(comp_results["A","p_value_adj"], 0.05)
  expect_lt(comp_results["B","p_value"], 0.05)
  expect_lt(comp_results["B","p_value_adj"], 0.05)
  expect_lt(comp_results["C","p_value"], 0.05)
  expect_lt(comp_results["C","p_value_adj"], 0.05)
})
