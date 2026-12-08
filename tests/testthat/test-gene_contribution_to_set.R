library(testthat)
library(GeneSCARAB)
library(circular)

test_that("gene_contribution_to_test returns a list, throws an error if 
phase_list is not a list of data frames with columns named names and phase and 
throws an error if rownames circa_result do not match names of phase_list", {
  set.seed(2345)
  phases.list.sd.clean <- example_prep()
  go.circa.table.sd <- complete_circular_table(
    phase.list = phases.list.sd.clean,
    hr.on.large.sets.th = 200,
    force.hr.th = 0.04,
    rao.on.large.sets.th = 200,
    force.rao.th = 0.04,
    iter.rao = 999, iter.hr = 999
  )
  gene_contributions <- gene_contribution_to_set(
    circa_result =
      go.circa.table.sd[1, ],
    phase_list = phases.list.sd.clean[rownames(
      go.circa.table.sd
    )[1]]
  )
  expect_type(gene_contributions, "list")
  
  colnames(phases.list.sd.clean[rownames(
    go.circa.table.sd
  )[1]][[1]]) <- c("names", "phases")
  expect_error(
    gene_contributions <- gene_contribution_to_set(
      circa_result =
        go.circa.table.sd[1, ],
      phase_list = phases.list.sd.clean[rownames(
        go.circa.table.sd
      )[1]]
    ),
    "Check that all tables in the list use names and phase"
  )
  
  colnames(phases.list.sd.clean[rownames(
    go.circa.table.sd
  )[1]][[1]]) <- c("names", "phase")
  names(phases.list.sd.clean) <- c("a", "b", "c")
  expect_error(
    gene_contributions <- gene_contribution_to_set(
      circa_result =
        go.circa.table.sd[1, ],
      phase_list = phases.list.sd.clean[rownames(
        go.circa.table.sd
      )[1]]
    ),
    "Names of circa_result rows do not match names of phase_list"
  )
})

test_that("results are the expected based on a predefined von Mises distribution 
and genes differently departing from it", {
  set.seed(123)
  hours_1 <- rvonmises(
    n = 40, mu = circular(16, units = "hours", template = "clock24"),
    kappa = 5)
  gen_1 <- rvonmises(
    n = 1, mu = circular(16, units = "hours", template = "clock24"),
    kappa = 5)
  gen_2 <- rvonmises(
    n = 1, mu = circular(6, units = "hours", template = "clock24"),
    kappa = 5)
  
  table_cont <- list(cont = data.frame(names = paste0("sample",seq_len(42)),
                            phase = c(hours_1, gen_1, gen_2)))
  
  go_circa_cont <- complete_circular_table(
    phase.list = table_cont,
    hr.on.large.sets.th = 200,
    force.hr.th = 0.04,
    rao.on.large.sets.th = 200,
    force.rao.th = 0.04,
    iter.rao = 999, iter.hr = 999
  )
  
  gene_cont_predef <- gene_contribution_to_set(
    circa_result =
      go_circa_cont[1, ],
    phase_list = table_cont[rownames(
      go_circa_cont
    )[1]]
  )
  
  expect_lt(gene_cont_predef[["cont"]]["sample42","Rho_rank"], 
            gene_cont_predef[["cont"]]["sample41","Rho_rank"])
  
  expect_lt(gene_cont_predef[["cont"]]["sample42","Rho_rank"], 
            gene_cont_predef[["cont"]]["sample1","Rho_rank"])
  
  expect_gt(gene_cont_predef[["cont"]]["sample42","Rho_diff"], 
            gene_cont_predef[["cont"]]["sample41","Rho_diff"])
  
  expect_gt(abs(gene_cont_predef[["cont"]]["sample42","Rho_diff"]), 
            abs(gene_cont_predef[["cont"]]["sample1","Rho_diff"]))
})
