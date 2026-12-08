library(testthat)
library(GeneSCARAB)


test_that("circular_boxplot runs without errors", {
  set.seed(2345)
  phases.list.sd.clean <- phases.list.sd.clean <- example_prep()
  go.circa.table.sd <- complete_circular_table(
    phase.list = phases.list.sd.clean,
    hr.on.large.sets.th = 200,
    force.hr.th = 0.04,
    rao.on.large.sets.th = 200,
    force.rao.th = 0.04,
    iter.rao = 999, iter.hr = 999
  )
  
  expect_no_error(
    circular_boxplot(go.circa.table.sd[seq_len(2), ],
                     color.palette = "Tam"
    )
  )
})
