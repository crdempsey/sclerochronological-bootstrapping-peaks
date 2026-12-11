#06_graph_tables.R
#Purpose: creating summary graphs and tables
#Inputs: data from precious codes
#Outputs: 
#Figures: Mn_raw.png,Gr2_Mg_moving_average.png, Gr2_Mg_peaks.png, 
#Gr2_Mg_prominence_raw.png, Gr2_Sr_moving_average.png, Gr2_Sr_prominence_raw.png, 
#Gr2_Sr_troughs.png
#Tables: Gr2_all_features_pvalues.csv,Gr2_peak_pvalues_summary.csv, Gr2_summary_counts.csv
#peak_pvalues_clean.csv

library("ggplot2")

#spatial lines from the uxrf
gr2_vlines <- list(
  geom_vline(xintercept = 1745, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 3418, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 5353, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 6805, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 7708, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 8165, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 8591, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 8768, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 9417, color = "gray", linewidth = 5, alpha = 0.6),
  geom_vline(xintercept = 9799, color = "gray", linewidth = 5, alpha = 0.6)
)
#combining dataframes
ma_df <- rbind(
  data.frame(elem = "Mg25", Distance = x[ok_Mg], ma = ma_Mg[ok_Mg],
             ma_ppm = ma_Mg[ok_Mg] + mu_Mg),
  data.frame(elem = "Sr88", Distance = x[ok_Sr], ma = ma_Sr[ok_Sr],
             ma_ppm = ma_Sr[ok_Sr] + mu_Sr)
)
#plotting raw Mn data 
Mn_raw <- ggplot(Gr2_noMn, aes(x = Distance, y = Mn55_ppm)) +
  geom_point(color = "firebrick", alpha = 0.6) +
  labs(title = "Gr2 Scatter plot of Mn vs Distance (um)",
       x = "Distance (um)", y = "Mn ppm") +
  theme_bw()

Mn_raw

ggsave(file.path("output", "figures", "Mn_raw.png"), Mn_raw,
       width = 10, height = 5, dpi = 300)

#plotting raw Sr and Mg data
ggplot() +
  geom_point(data = Gr2_quantile_Mg,
             aes(x = Distance, y = Mg25_ppm),
             colour = "forestgreen", alpha = 0.6) +
  geom_point(data = Gr2_quantile_Sr,
             aes(x = Distance, y = Sr88_ppm),
             colour = "steelblue", alpha = 0.6) +
  labs(title = "Gr2 Scatter plot of Mg & Sr vs Distance (um), IQR outliers removed | blue = Sr | green = Mg",
       x = "Distance (um)", y = "PPM") +
  theme_bw()

#Mg: plain moving average
Mg_ma_fig <- ggplot(ma_df[ma_df$elem == "Mg25", ], aes(Distance, ma_ppm)) +
  geom_line(colour = "forestgreen") +
  scale_x_continuous(breaks = seq(0, 12000, by = 1000)) +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  labs(x = "Distance (um)", y = "Mg detrended moving average (ppm)",
       title = "Gr2 Mg moving average") +
  theme_bw()

# Sr: plain moving average
Sr_ma_fig <- ggplot(ma_df[ma_df$elem == "Sr88", ], aes(Distance, ma_ppm)) +
  geom_line(colour = "steelblue") +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  scale_x_continuous(breaks = seq(1000, 12000, by = 1000)) +
  labs(x = "Distance (um)", y = "Sr detrended moving average (ppm)",
       title = "Gr2 Sr moving average") +
  theme_bw()

Mg_ma_fig
Sr_ma_fig

ggsave(file.path("output", "figures", "Gr2_Mg_moving_average.png"), Mg_ma_fig,
       width = 10, height = 5, dpi = 300)
ggsave(file.path("output", "figures", "Gr2_Sr_moving_average.png"), Sr_ma_fig,
       width = 10, height = 5, dpi = 300)

#Mg prominence plot 
Mg_prominence_raw <- ggplot(Gr2_cov, aes(Distance, Mg25_detrended_ma + mu_Mg)) +
  gr2_vlines +
  geom_line(colour = "forestgreen", na.rm = TRUE) +
  geom_hline(yintercept = mu_Mg, linetype = "dashed") +
  geom_point(data = Mg_peaks,
             aes(Distance, height + mu_Mg, size = prominence,
                 colour = type, shape = type)) +
  scale_colour_manual(values = c(peak = "red")) +
  scale_shape_manual(values = c(peak = 17, trough = 25)) +
  coord_cartesian(xlim = c(min_dist, max(Gr2_cov$Distance, na.rm = TRUE))) +
  labs(title = "Raw Data Prominence", x = "Real Distance (um)",
       y = "Mg moving average (ppm)") +
  theme_bw()

#Sr prominence plot 
Sr_prominence_raw <- ggplot(Gr2_cov, aes(Distance, Sr88_detrended_ma + mu_Sr)) +
  gr2_vlines +
  geom_line(colour = "steelblue", na.rm = TRUE) +
  geom_hline(yintercept = mu_Sr, linetype = "dashed") +
  geom_point(data = Sr_prominent,
             aes(Distance, height + mu_Sr, size = prominence,
                 colour = type, shape = type)) +
  scale_colour_manual(values = c(trough = "red")) +
  scale_shape_manual(values = c(peak = 17, trough = 25)) +
  coord_cartesian(xlim = c(min_dist, max(Gr2_cov$Distance, na.rm = TRUE))) +
  labs(title = "Raw Data Prominence", x = "Real Distance (um)",
       y = "Sr moving average (ppm)") +
  theme_bw()

Mg_prominence_raw
Sr_prominence_raw 

ggsave(file.path("output", "figures", "Gr2_Mg_prominence_raw.png"), Mg_ma_fig,
       width = 10, height = 5, dpi = 300)
ggsave(file.path("output", "figures", "Gr2_Sr_prominence_raw.png"), Sr_ma_fig,
       width = 10, height = 5, dpi = 300)

#loading results from 05_bootstrap
res <- readRDS("gr2_results.rds")
p_clean <- res$p_clean
x       <- res$x
ma_Mg   <- res$ma_Mg
ok_Mg   <- res$ok_Mg
ma_Sr   <- res$ma_Sr
ok_Sr   <- res$ok_Sr
mu_Mg   <- res$mu_Mg
mu_Sr   <- res$mu_Sr
x <- Gr2_cov$Distance

print(p_clean, row.names = FALSE)
write.csv(p_clean, file.path("output","tables","peak_pvalues_clean.csv"), row.names = FALSE)


#Bootstrapping graphs

#Mg boostrapping figure
Mg_boostrap_peaks <- ggplot(ma_df[ma_df$elem == "Mg25", ], aes(Distance, ma_ppm)) +
  gr2_vlines +
  scale_x_continuous(breaks = seq(0, 12000, by = 1000)) +
  geom_line(colour = "forestgreen") +
  geom_point(data = p_clean[p_clean$elem == "Mg25", ],
             aes(y = height_ppm, colour = significant, shape = type), size = 3) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                      name = "Beats 95% bar") +
  scale_shape_manual(values = c(peak = 17, trough = 25), name = NULL) +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  labs(x = "Distance (um)", y = "Mg detrended moving average (ppm)",
       title = "Gr2 Mg prominent peaks (bootstrapped)") +
  theme_bw()

#Sr boostrapping figure
Sr_bootstrap_peaks <- ggplot(ma_df[ma_df$elem == "Sr88", ], aes(Distance, ma_ppm)) +
  gr2_vlines +
  scale_x_continuous(breaks = seq(0, 12000, by = 1000)) +
  geom_line(colour = "steelblue") +
  geom_point(data = p_clean[p_clean$elem == "Sr88", ],
             aes(y = height_ppm, colour = significant, shape = type), size = 3) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                      name = "Beats 95% bar") +
  scale_shape_manual(values = c(peak = 17, trough = 25), name = NULL) +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  labs(x = "Distance (um)", y = "Sr detrended moving average (ppm)",
       title = "Gr2 Sr prominent troughs") +
  theme_bw()

Mg_boostrap_peaks
Sr_bootstrap_peaks

ggsave(file.path("output", "figures", "Gr2_Mg_peaks.png"), Mg_boostrap_peaks,
       width = 10, height = 5, dpi = 300)

ggsave(file.path("output", "figures", "Gr2_Sr_troughs.png"), Sr_bootstrap_peaks,
       width = 10, height = 5, dpi = 300)


#main summary table: the features that pass filters
write.csv(p_clean, file.path("output", "tables", "Gr2_peak_pvalues_summary.csv"),
          row.names = FALSE)

#all feature summary
write.csv(p_all[order(p_all$elem, p_all$Distance),
                c("elem", "type", "Distance", "height", "prominence",
                  "p_value", "significant")],
          file.path("output", "tables", "Gr2_all_features_pvalues.csv"),
          row.names = FALSE)

#summary counts 
summary_tbl <- data.frame(
  elem          = c("Mg25", "Sr88"),
  n_features    = c(sum(p_clean$elem == "Mg25"), sum(p_clean$elem == "Sr88")),
  n_significant = c(sum(p_clean$elem == "Mg25" & p_clean$significant),
                    sum(p_clean$elem == "Sr88" & p_clean$significant))
)
write.csv(summary_tbl, file.path("output", "tables", "Gr2_summary_counts.csv"),
          row.names = FALSE)
