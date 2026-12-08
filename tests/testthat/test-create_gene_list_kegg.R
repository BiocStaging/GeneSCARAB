library(testthat)
library(GeneSCARAB)

test_that("create_gene_list_kegg returns a list, throws an error if KO or ID column do not coincide with
          those of the package and throws an error if prefix or species are not supported ", {
    org_Otaurireduced_eg_db <- load_example_annot()
    ko.list.test <- create_gene_list_kegg(
        ko_vector = "K10666", org.package = org_Otaurireduced_eg_db,
        ko_column = "KO", id_column = "GID", ko_prefix = "map",
        species = "plants"
    )
    expect_type(ko.list.test, "list")
    
    expect_error(
      ko.list.test <- create_gene_list_kegg(
        ko_vector = "K10666", org.package = org_Otaurireduced_eg_db,
        ko_column = "KOT", id_column = "GID", ko_prefix = "map",
        species = "plants"
      ),
      "ID or KO column names do not match"
    )
    
    expect_error(
      ko.list.test <- create_gene_list_kegg(
        ko_vector = "K10666", org.package = org_Otaurireduced_eg_db,
        ko_column = "KO", id_column = "GIDS", ko_prefix = "map",
        species = "plants"
      ),
      "ID or KO column names do not match"
    )
    
    expect_error(
      ko.list.test <- create_gene_list_kegg(
        ko_vector = "K10666", org.package = org_Otaurireduced_eg_db,
        ko_column = "KO", id_column = "GID", ko_prefix = "ole",
        species = "plants"
      ),
      "should be one of"
    )
    
    expect_error(
      ko.list.test <- create_gene_list_kegg(
        ko_vector = "K10666", org.package = org_Otaurireduced_eg_db,
        ko_column = "KO", id_column = "GID", ko_prefix = "map",
        species = "horses"
      ),
      "should be one of"
    )
})
