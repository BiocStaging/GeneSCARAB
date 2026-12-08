library(testthat)
library(GeneSCARAB)
library(GSEABase)

test_that("gene_list_to_phases returns a list, throws an error if phase table
is not a two-column data.frame with columns named names and phase", {
    org_Otaurireduced_eg_db <- load_example_annot()
    data("circa_table_genescarab")

    total_phases_table_sd <- data.frame(
        names = rownames(circa_table_genescarab),
        phase = as.numeric(
            circa_table_genescarab[["sd.peak.time.hours"]]
        )
    )
    go.list.test <- create_gene_list_go(
        go_vector = "GO:0005515",
        org.package = org_Otaurireduced_eg_db, go_column = "GO",
        id_column = "GID"
    )
    list_result <- gene_list_to_phases(go.list.test, total_phases_table_sd)
    expect_type(list_result, "list")
    
    colnames(total_phases_table_sd) <- c("ids", "acrophase")
    expect_error(
      list_result <- gene_list_to_phases(
        go.list.test,
        total_phases_table_sd
      ),
      "names and phase"
    )
})

test_that("gene_list_to_phases is able to handle GSEAbase objects", {
  org_Otaurireduced_eg_db <- load_example_annot()
  annotations <- AnnotationDbi::select(
    org_Otaurireduced_eg_db,
    keys = AnnotationDbi::keys(
      org_Otaurireduced_eg_db,
      keytype = "GID"
    ),
    columns = "GO",
    keytype = "GID"
  )
  annotations <- unique(
    annotations[!is.na(annotations$GO) & !is.na(annotations$GID), ]
  )
  
  gene_sets <- split(annotations$GID, annotations$GO)
  gene_set_objects <- lapply(names(gene_sets), function(go) {
    GeneSet(
      geneIds = unique(gene_sets[[go]]),
      setName = go,
      geneIdType = NullIdentifier(),
      collectionType = GOCollection()
    )
  })
  gsc <- GeneSetCollection(gene_set_objects[seq_len(3)])
  
  
  go.list.test <- create_gene_list_go(
    go_vector = names(gsc),
    org.package = org_Otaurireduced_eg_db, go_column = "GO",
    id_column = "GID"
  )
  go.list.test <- go.list.test[names(gsc)]

  data("circa_table_genescarab")
  total_phases_table_sd <- data.frame(
    names = rownames(circa_table_genescarab),
    phase = as.numeric(
      circa_table_genescarab[["sd.peak.time.hours"]]
    )
  )
  
  list_result_list <- gene_list_to_phases(go.list.test, total_phases_table_sd)
  list_result_gsea <- gene_list_to_phases(gsc, total_phases_table_sd)
  
  # Structure should be maintained
  expect_type(list_result_gsea, "list")
  expect_type(list_result_list, "list")
  
  # Names should be the same
  expect_all_true(names(list_result_list) %in% names(list_result_gsea))
  expect_all_true(names(list_result_gsea) %in% names(list_result_list))
  
  # Names of column names should still be names and phase
  expect_all_true(colnames(list_result_gsea[[1]]) %in% c("names", "phase"))
  
  # All gene ids in list_result_gsea should be contained in 
  # list_result_list. Not the other way around as create_gene_list_go
  # incorporates offspring information
  expect_all_true(as.character(unlist(sapply(
    list_result_gsea, function(x) x[["names"]]))) %in%
      as.character(unlist(sapply(
        list_result_list[names(list_result_gsea)], function(x) x[["names"]]))))
})
  