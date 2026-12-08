# Script for generation of kegg_pathways_per_species object

# This dataset is contains the list of KEGG pathways associated to each
# group of organisms: bacteria, archaea, animals, plants, fungi and protists
# KEGG results are subjected to the conditions that can be found in 
# https://www.genome.jp/kegg/legal.html.

# It's generated trough the KEGGREST package, by iterating trough all organisms
# and retaining their phylogeny and unique pathways
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# if (!requireNamespace("KEGGREST", quietly = TRUE))
#   BiocManager::install("KEGGREST")
library(KEGGREST)

# Example for plants
# Retrieve all plants in KEGGs and retain their codes
plants <- keggList("genome", "plants")
plants <- as.data.frame(plants)
plant_codes <- sapply(strsplit(plants$plants, ";"), function(x) x[[1]])

# Function to retrieve pathways for one specific organism given its code
get_paths_one_org <- function(code) {
  
  out <- tryCatch({
    
    pathways <- keggLink("pathway", code)
    
    if (length(pathways) == 0)
      return(character())
    
    # Extract pathway IDs
    unique(sub(".*:", "", pathways))
    
  }, error = function(e) {
    warning("Could not retrieve pathways for ", code)
    character()
  })
  
  return(out)
}

# Iterate trough organisms and clean results
path_list <- vector("list", length(plant_codes))

for (i in seq_along(plant_codes)) {
  
  message("Processing ", plant_codes[i],
          " (", i, "/", length(plant_codes), ")")
  
  path_list[[i]] <- get_paths_one_org(plant_codes[i])
  
  Sys.sleep(0.35)
}

plant_pathways <- sort(unique(unlist(path_list)))
plants <- unique(sub("^[a-zA-Z]+", "", plant_pathways))

# This returns the results for plants. To generate it for all of the taxonomic
# groups, we substituted the "plants" of keggList("genome", "plants") by
# "animals", "fungi", "bacteria", "archaea" "and protists" and joined as 
# follows to create the final object
kegg_pathways_per_species <- list(bacteria = bacteria, archaea = archaea,
                                  protists = protists, fungi = fungi,
                                  plants = plants, animals = animals)




























