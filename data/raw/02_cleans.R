#02_clean.R
# Purpose: cleaning data from diagenetic signal and outliers
# Inputs: data/processed/Gr2R.csv
# Outputs: data/processed/laser_data_cleaned.csv

library("dplyr")
library("tidyverse")
library("readr")
library("here")
raw <- read.csv(here("data", "raw", "Gr2R.csv"))

#Taking out diagenetic Mn
Gr2_noMn <- raw %>% filter(Mn55_ppm <= 250)

#Calculating IQR of Mg
Q1Mg     <- quantile(Gr2_noMn$Mg25_ppm, 0.25, na.rm = TRUE)
Q3Mg     <- quantile(Gr2_noMn$Mg25_ppm, 0.75, na.rm = TRUE)
IQR_mg <- Q3Mg - Q1Mg

#removing outliers based on IQRMg
Gr2_quantile_Mg <- Gr2_noMn %>%
  mutate(original_index = row_number()) %>%
  filter(
    !is.na(Mg25_ppm),
    Mg25_ppm >= (Q1Mg - 1.5 * IQR_mg),
    Mg25_ppm <= (Q3Mg + 1.5 * IQR_mg)
  )

#Calculating IQR of Sr
Q1Sr     <- quantile(Gr2_noMn$Sr88_ppm, 0.25, na.rm = TRUE)
Q3Sr    <- quantile(Gr2_noMn$Sr88_ppm, 0.75, na.rm = TRUE)
IQR_sr <- Q3Sr - Q1Sr

#removing outliers based on IQR
Gr2_quantile_Sr <- Gr2_noMn %>%
  mutate(original_index = row_number()) %>%
  filter(
    !is.na(Sr88_ppm),
    Sr88_ppm >= (Q1Sr - 1.5 * IQR_sr),
    Sr88_ppm <= (Q3Sr + 1.5 * IQR_sr)
  )

#Combining the Mg and Sr frame
Gr2_cov <- inner_join(
  Gr2_quantile_Mg %>% select(original_index, Distance, Mg25_ppm, Mn55_ppm),
  Gr2_quantile_Sr %>% select(original_index, Sr88_ppm),
  by = "original_index"
) %>%
  arrange(Distance)

#Rolling covariances (covariance over 90% percentile could be diagenetic)
window_size <- 15

Gr2_cov$cov_Sr_Mg <- zoo::rollapply(
  cbind(Gr2_cov$Sr88_ppm, Gr2_cov$Mg25_ppm),
  width = window_size,
  FUN = function(x) cov(x[, 1], x[, 2], use = "complete.obs"),
  by.column = FALSE, fill = NA, align = "center"
)

Gr2_cov$cov_Sr_Mn <- zoo::rollapply(
  cbind(Gr2_cov$Sr88_ppm, Gr2_cov$Mn55_ppm),
  width = window_size,
  FUN = function(x) cov(x[, 1], x[, 2], use = "complete.obs"),
  by.column = FALSE, fill = NA, align = "center"
)

#Setting the max of 90th percentile
thr_Sr_Mg <- quantile(Gr2_cov$cov_Sr_Mg, 0.90, na.rm = TRUE)
thr_Sr_Mn <- quantile(Gr2_cov$cov_Sr_Mn, 0.90, na.rm = TRUE)
Gr2_cov$cov_Sr_Mg[Gr2_cov$cov_Sr_Mg > thr_Sr_Mg] <- NA
Gr2_cov$cov_Sr_Mn[Gr2_cov$cov_Sr_Mn > thr_Sr_Mn] <- NA

# Report what was removed so the reader can judge it
clean <- Gr2_cov 
message(nrow(raw) - nrow(clean), " of ", nrow(raw), " rows removed during cleaning")
write.csv(clean, here("data", "processed", "laser_data_cleaned"), row.names = FALSE)