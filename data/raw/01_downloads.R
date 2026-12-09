#downloading data from zenodo because it's too large for github 

#Zenodo download URL
url <- paste0(
  "https://zenodo.org/records/25024130/files/Gr2R.csv?download=1"
)

#Downloading CSV
download.file(
  url,
  destfile = "data/raw/Gr2R.csv",
  mode = "wb"
)
