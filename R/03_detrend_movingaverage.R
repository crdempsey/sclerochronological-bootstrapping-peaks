#03_detrend_movingaverage.R
# Purpose: detrend the data and calculate a moving average
# Inputs: data/processed/laser_data_cleaned.csv
# Outputs: Gr2_cov$Mg25_detrended_ma, Gr2_cov$Sr88_detrended_ma

clean <- Gr2_cov

#LOESS detrend Mg and Sr 
loess_span <- 0.5

fit_Mg <- loess(Mg25_ppm ~ Distance, data = Gr2_cov,
                span = loess_span, degree = 2, na.action = na.exclude)
fit_Sr <- loess(Sr88_ppm ~ Distance, data = Gr2_cov,
                span = loess_span, degree = 2, na.action = na.exclude)

Gr2_cov$Mg25_detrended <- residuals(fit_Mg)
Gr2_cov$Sr88_detrended <- residuals(fit_Sr)

## moving average 

ma_window <- 150  

Gr2_cov$Mg25_detrended_ma <- zoo::rollmean(Gr2_cov$Mg25_detrended, k = ma_window,
                                           fill = NA, align = "center")
Gr2_cov$Sr88_detrended_ma <- zoo::rollmean(Gr2_cov$Sr88_detrended, k = ma_window,
                                           fill = NA, align = "center")

