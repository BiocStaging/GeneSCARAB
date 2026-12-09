library(testthat)
library(GeneSCARAB)
library(circular)

test_that("complete_circular_table_grouped returns a data.frame, throws an error 
if phase.list is not a list of data frames with columns named names and phase,
throws an error if the column phase of any of the tables is not numeric and 
throws an error if phases_list is not a named list", {
  set.seed(2345)
  phases.list.sd.clean <- example_prep(grouped = TRUE)
  go.circa.table.sd <- complete_circular_table_grouped(
    phase.list = phases.list.sd.clean,
    hr.on.large.sets.th = 200,
    force.hr.th = 0.04,
    rao.on.large.sets.th = 200,
    force.rao.th = 0.04,
    iter.rao = 999, iter.hr = 999, n_bins = 24
  )
  expect_type(go.circa.table.sd, "list")
  
  colnames(phases.list.sd.clean[[1]]) <- c("names", "phases")
  expect_error(
    go.circa.table.sd <- complete_circular_table_grouped(
      phase.list = phases.list.sd.clean,
      hr.on.large.sets.th = 200,
      force.hr.th = 0.04,
      rao.on.large.sets.th = 200,
      force.rao.th = 0.04,
      iter.rao = 999, iter.hr = 999, n_bins = 24
    ),
    "Each phase table must have exactly the columns names and phase"
  )
  
  colnames(phases.list.sd.clean[[1]]) <- c("names", "phase")
  phases.list.sd.clean[[1]]$phase <- "a"
  expect_error(
    go.circa.table.sd <- complete_circular_table_grouped(
      phase.list = phases.list.sd.clean,
      hr.on.large.sets.th = 200,
      force.hr.th = 0.04,
      rao.on.large.sets.th = 200,
      force.rao.th = 0.04,
      iter.rao = 999, iter.hr = 999, n_bins = 24
    ),
    "must be a numeric vector of phases"
  )
  
  phases.list.sd.clean[[1]]$phase <- 1
  names(phases.list.sd.clean) <- NULL
  expect_error(
    go.circa.table.sd <- complete_circular_table_grouped(
      phase.list = phases.list.sd.clean,
      hr.on.large.sets.th = 200,
      force.hr.th = 0.04,
      rao.on.large.sets.th = 200,
      force.rao.th = 0.04,
      iter.rao = 999, iter.hr = 999, n_bins = 24
    ),
    "must be a named list"
  )
})


test_that("results are the expected based on a predefined mean, concentration
          and distributions (uniform vs von Mises)", {
            set.seed(123)
            hours_uniform <- trunc(rcircularuniform(
              n = 100, control.circular = list(units = "hours",template = "clock24")))
            hours_vonmises <- trunc(rvonmises(
              n = 100, mu = circular(12, units = "hours", template = "clock24"),
              kappa = 2))
            phases.list.sd.clean <- list(
              uni = data.frame(names = paste0("sample",seq_len(100)),
                               phase = hours_uniform),
              vonmises = data.frame(names = paste0("sample",seq_len(100)),
                                    phase = hours_vonmises)
            )
            go.circa.table.sd <- complete_circular_table_grouped(
              phase.list = phases.list.sd.clean,
              hr.on.large.sets.th = 200,
              force.hr.th = 0.04,
              rao.on.large.sets.th = 200,
              force.rao.th = 0.04,
              iter.rao = 999, iter.hr = 999, n_bins = 24
            )
            
            expect_gt(go.circa.table.sd["uni","kuiper_p_value_adj"], 0.05)
            expect_gt(go.circa.table.sd["uni","rayleigh_p_value_adj"], 0.05)
            expect_gt(go.circa.table.sd["uni","hr_p_value_adj"], 0.05)
            expect_gt(go.circa.table.sd["uni","rao_p_value_adj"], 0.05)
            
            expect_lt(go.circa.table.sd["vonmises","rayleigh_p_value_adj"], 0.05)
            expect_true(go.circa.table.sd["vonmises","mean"] > 10 && 
                          go.circa.table.sd["vonmises","mean"] < 14)
            expect_true(go.circa.table.sd["vonmises","var"] > 0.2 && 
                          go.circa.table.sd["vonmises","var"] < 0.4)
            expect_all_true(is.na(as.numeric(go.circa.table.sd["vonmises",c(
              "hr_p_value", "hr_p_value_adj", "rao_p_value", "rao_p_value_adj",
              "kuiper_p_value", "kuiper_p_value_adj")])))
          })
