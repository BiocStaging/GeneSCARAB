library(testthat)
library(GeneSCARAB)
library(circular)

test_that("test_against_gen_dist returns a data.frame, throws an error if 
phase.list is not a list of data frames with columns named names and phase and 
throws an error if total.phase.table does not contain a column named phase", {
  data("circa_table_genescarab")
  total_phases_table_sd <- data.frame(
    names = rownames(circa_table_genescarab),
    phase = as.numeric(
      circa_table_genescarab[["sd.peak.time.hours"]]
    )
  )
  set.seed(2345)
  phases.list.sd.clean <- example_prep()
  not_experimentally_distributed_gos <- test_against_gen_dist(
    phases.list.sd.clean,
    total_phases_table_sd
  )
  expect_type(not_experimentally_distributed_gos, "list")
  
  
  
  colnames(phases.list.sd.clean[[1]]) <- c("names", "phases")
  expect_error(
    not_experimentally_distributed_gos <- test_against_gen_dist(
      phases.list.sd.clean,
      total_phases_table_sd
    ),
    "Check that all tables in the list use names and phase"
  )
  
  
  colnames(phases.list.sd.clean[[1]]) <- c("names", "phase")
  colnames(total_phases_table_sd) <- c("names", "phases")
  expect_error(
    not_experimentally_distributed_gos <- test_against_gen_dist(
      phases.list.sd.clean,
      total_phases_table_sd
    ),
    "must have a column named phase"
  )
})

test_that("results are the expected based on predefined general and 
          specific distributions. Check for both mean and variance 
          differences", {
            set.seed(123)
            hours_general <- rvonmises(
              n = 300, mu = circular(12, units = "hours", template = "clock24"),
              kappa = 2)
            hours_1 <- rvonmises(
              n = 100, mu = circular(12, units = "hours", template = "clock24"),
              kappa = 2)
            hours_2 <- rvonmises(
              n = 100, mu = circular(8, units = "hours", template = "clock24"),
              kappa = 2)
            hours_3 <- rvonmises(
              n = 100, mu = circular(12, units = "hours", template = "clock24"),
              kappa = 4)
            
            list_spe <- list(
              A = data.frame(names = paste0("sample",seq_len(100)),
                             phase = hours_1),
              B = data.frame(names = paste0("sample",seq_len(100)),
                             phase = hours_2),
              C = data.frame(names = paste0("sample",seq_len(100)),
                             phase = hours_3)
            )
            gen_table <- data.frame(names = paste0("sample",seq_len(300)), 
                                    phase = hours_general)
            
            not_exp_dist <- test_against_gen_dist(
              list_spe,
              gen_table
            )
            
            expect_gt(not_exp_dist["A","gen_dist_p_value"], 0.05)
            expect_gt(not_exp_dist["A","gen_dist_p_value_adj"], 0.05)
            expect_lt(not_exp_dist["B","gen_dist_p_value"], 0.05)
            expect_lt(not_exp_dist["B","gen_dist_p_value_adj"], 0.05)
            expect_lt(not_exp_dist["C","gen_dist_p_value"], 0.05)
            expect_lt(not_exp_dist["C","gen_dist_p_value_adj"], 0.05)
          })
