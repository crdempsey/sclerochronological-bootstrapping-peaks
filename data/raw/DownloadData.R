
# Zenodo download URL
url <- paste0(
  "https://zenodo.org/records/25024130/files/Gr2R.csv?download=1"
)

# Download CSV
download.file(
  url,
  destfile = "data/raw/Gr2R.csv",
  mode = "wb"
)
