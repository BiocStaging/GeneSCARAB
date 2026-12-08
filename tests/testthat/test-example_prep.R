library(testthat)
library(GeneSCARAB)

test_that("example_prep returns the correct structure for each of its 
          parameters", {
            set.seed(2345)
            ex_default <- example_prep()
            expect_type(ex_default, "list")
            expect_equal(length(ex_default), 3)
            expect_all_true(names(ex_default) %in% c(
              "GO:0006810", "GO:0006869", "GO:0008150"))
            expect_all_true(colnames(ex_default[["GO:0006810"]]) %in% c(
              "names", "phase"
            ))
            
            set.seed(2345)
            ex_grouped <- example_prep(grouped = TRUE)
            expect_type(ex_grouped, "list")
            expect_equal(length(ex_grouped), 3)
            expect_all_true(names(ex_grouped) %in% c(
              "GO:0006810", "GO:0006869", "GO:0008150"))
            expect_all_true(as.logical(sapply(ex_grouped[["GO:0006810"]]["phase"],
                                   function(x) x %% 1 == 0)))
            expect_all_true(colnames(ex_grouped[["GO:0006810"]]) %in% c(
              "names", "phase"
            ))
            
            set.seed(2345)
            ex_comparison <- example_prep(comparison = TRUE)
            expect_type(ex_comparison, "list")
            expect_equal(length(ex_comparison), 2)
            expect_all_true(names(ex_comparison) %in% c("list_sd", "list_ld"))
            expect_equal(length(ex_comparison[["list_sd"]]), 3)
            expect_equal(length(ex_comparison[["list_ld"]]), 3)
            expect_all_true(names(ex_comparison[["list_sd"]]) %in% c(
              "GO:0006810", "GO:0006869", "GO:0008150"))
            expect_all_true(names(ex_comparison[["list_sd"]]) %in% c(
              "GO:0006810", "GO:0006869", "GO:0008150"))
            expect_all_true(colnames(ex_comparison[["list_ld"]][[
              "GO:0006810"]]) %in% c("names", "phase"))
            expect_all_true(colnames(ex_comparison[["list_sd"]][[
              "GO:0006810"]]) %in% c("names", "phase"))
            
            set.seed(2345)
            ex_comp <- example_prep(complete = TRUE)
            expect_type(ex_comp, "list")
            expect_equal(length(ex_comp), 264)
            expect_all_true(c("GO:0006810", "GO:0006869", "GO:0008150") %in%
                              names(ex_comp))
            expect_all_true(colnames(ex_comp[["GO:0006810"]]) %in% c(
              "names", "phase"))
          })
