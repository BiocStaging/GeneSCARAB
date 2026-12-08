library(testthat)
library(GeneSCARAB)
library(circular)

test_that("multimodal_analysis returns a list and returns an error if 
phase_table does not contain a column named phase", {
  set.seed(2345)
  phases.list.sd.clean <- example_prep(complete = TRUE)
  go.circa.table.sd <- complete_circular_table(
    phase.list = phases.list.sd.clean,
    hr.on.large.sets.th = 200,
    force.hr.th = 0.04,
    rao.on.large.sets.th = 200,
    force.rao.th = 0.04,
    iter.rao = 999, iter.hr = 999
  )
  multi_table <- go.circa.table.sd[which(
    go.circa.table.sd$hr_p_value < 0.05 &
      go.circa.table.sd$n > 2
  ), ]
  multi_go <- rownames(multi_table)[1]
  phase_table_multi_go <- phases.list.sd.clean[[multi_go]]
  multimodal_list <- multimodal_analysis(phase_table_multi_go)
  expect_type(multimodal_list, "list")
  
  colnames(phase_table_multi_go) <- c("names", "phases")
  expect_error(
    multimodal_list <- multimodal_analysis(phase_table_multi_go),
    "No column named phase detected in phase_table"
  )
})

test_that("results are the expected based on a predefined bimodal distribution 
of known means and variances", {
  set.seed(123)
  hours_1 <- rvonmises(
    n = 20, mu = circular(16, units = "hours", template = "clock24"),
    kappa = 5)
  hours_2 <- rvonmises(
    n = 20, mu = circular(4, units = "hours", template = "clock24"),
    kappa = 5)
  
  table_multi <- data.frame(names = paste0("sample",seq_len(40)),
                            phase = c(hours_1, hours_2))
  
  multi_list <- multimodal_analysis(table_multi)
  
  expect_equal(multi_list[["expected_modes"]], 2)
  expect_lt(multi_list[["expected_p_value"]], 0.05)
  expect_true(multi_list[["summary"]]["cluster_1","n"] > 17)
  expect_true(multi_list[["summary"]]["cluster_2","n"] > 17)
  expect_true(multi_list[["summary"]]["cluster_1","mean"] > 3 &&
                multi_list[["summary"]]["cluster_1","mean"] < 5)
  expect_true(multi_list[["summary"]]["cluster_2","mean"] > 15 &&
                multi_list[["summary"]]["cluster_2","mean"] < 17)
})

