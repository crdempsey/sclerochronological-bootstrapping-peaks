# run_all.R — rebuilds every output from raw data, then renders the report.
# Usage: open project-name.Rproj, then source("run_all.R")

renv::restore(prompt = FALSE) # install exact package versions
scripts <- c("01_downloads.R", "02_cleans.R", "03_detrend_movingaverage.R", "04_peaks.R",
             "05_bootstrap.R", "06_graphs_tables.R",)
for (s in scripts) {
  message("Running ", s)
  source(here::here("R", s), echo = FALSE)
}
quarto::quarto_render("report.qmd")
writeLines(capture.output(sessionInfo()), here::here("output", "session_info.txt"))
message("Done.")