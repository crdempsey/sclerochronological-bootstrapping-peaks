install.packages("zen4R")
library(zen4R)

# Zenodo DOI
doi <- "10.5281/zenodo.25024130"

# Download files
Gr2 <- download_zenodo(doi, path = "data")