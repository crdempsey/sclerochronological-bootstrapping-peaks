#Plots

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

#plotting raw Mn data 
ggplot(Gr2_noMn, aes(x = Distance, y = Mn55_ppm)) +
  geom_point(color = "firebrick", alpha = 0.6) +
  geom_hline(yintercept = 250) +
  labs(title = "Gr2 Scatter plot of Mn vs Distance (um)",
       x = "Distance (um)", y = "Mn ppm") +
  theme_bw()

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

#end of test tables and graphs 

x <- Gr2_cov$Distance

#Mg
ma_Mg <- zoo::rollmean(Gr2_cov$Mg25_detrended, k = k, fill = NA, align = "center")
ok_Mg <- !is.na(ma_Mg)

p_Mg <- as.data.frame(get_prominences(ma_Mg[ok_Mg], x[ok_Mg], label = "Mg25_detrended_ma"))
p_Mg <- p_Mg[p_Mg$type == "peak", ]          # <- here
p_Mg$p_value     <- sapply(p_Mg$prominence, function(p) mean(fake_max >= p, na.rm = TRUE))
p_Mg$bar_95      <- as.numeric(bar)
p_Mg$significant <- p_Mg$prominence > p_Mg$bar_95
p_Mg$elem        <- "Mg25"
p_Mg$sd_thr      <- sd(ma_Mg, na.rm = TRUE)

#Sr
ma_Sr <- zoo::rollmean(Gr2_cov$Sr88_detrended, k = k, fill = NA, align = "center")
ok_Sr <- !is.na(ma_Sr)

p_Sr <- as.data.frame(get_prominences(ma_Sr[ok_Sr], x[ok_Sr], label = "Sr88_detrended_ma"))
p_Sr <- p_Sr[p_Sr$type == "trough", ]          # <- here
p_Sr$p_value     <- sapply(p_Sr$prominence, function(p) mean(fake_max_Sr >= p, na.rm = TRUE))
p_Sr$bar_95      <- as.numeric(bar_Sr)
p_Sr$significant <- p_Sr$prominence > p_Sr$bar_95
p_Sr$elem        <- "Sr88"
p_Sr$sd_thr      <- sd(ma_Sr, na.rm = TRUE)

## combine and trim (1000 um onward, prominence > 1 SD)
p_all   <- rbind(p_Mg, p_Sr)
p_clean <- p_all[p_all$Distance >= 1000 & p_all$prominence > p_all$sd_thr, ]

p_clean$p_label <- ifelse(p_clean$p_value == 0, "<0.001", format(p_clean$p_value))

# flat baseline = mean of the LOESS trend, so detrended values read as ppm
mu_Mg <- mean(fitted(fit_Mg), na.rm = TRUE)
mu_Sr <- mean(fitted(fit_Sr), na.rm = TRUE)

p_clean$height_ppm <- p_clean$height + ifelse(p_clean$elem == "Mg25", mu_Mg, mu_Sr)

p_clean <- p_clean[order(p_clean$elem, p_clean$Distance),
                   c("elem", "type", "Distance", "height", "height_ppm",
                     "prominence", "p_label", "significant")]

print(p_clean, row.names = FALSE)
write.csv(p_clean, "peak_pvalues_clean.csv", row.names = FALSE)


##graphs

ma_df <- rbind(
  data.frame(elem = "Mg25", Distance = x[ok_Mg], ma = ma_Mg[ok_Mg],
             ma_ppm = ma_Mg[ok_Mg] + mu_Mg),
  data.frame(elem = "Sr88", Distance = x[ok_Sr], ma = ma_Sr[ok_Sr],
             ma_ppm = ma_Sr[ok_Sr] + mu_Sr)
)

Mg_fig <- ggplot(ma_df[ma_df$elem == "Mg25", ], aes(Distance, ma_ppm)) +
  gr2_vlines +
  scale_x_continuous(breaks = seq(0, 12000, by = 500)) +
  geom_line(colour = "grey40") +
  geom_hline(yintercept = mu_Mg, linetype = "dashed") +
  geom_point(data = p_clean[p_clean$elem == "Mg25", ],
             aes(y = height_ppm, colour = significant, shape = type), size = 3) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                      name = "Beats 95% bar") +
  scale_shape_manual(values = c(peak = 17, trough = 25), name = NULL) +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  labs(x = "Distance (um)", y = "Mg detrended moving average (ppm)",
       title = "Gr2 Mg prominent peaks") +
  theme_bw()

Sr_fig <- ggplot(ma_df[ma_df$elem == "Sr88", ], aes(Distance, ma_ppm)) +
  gr2_vlines +
  scale_x_continuous(breaks = seq(0, 12000, by = 500)) +
  geom_line(colour = "grey40") +
  geom_hline(yintercept = mu_Sr, linetype = "dashed") +
  geom_point(data = p_clean[p_clean$elem == "Sr88", ],
             aes(y = height_ppm, colour = significant, shape = type), size = 3) +
  scale_colour_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey60"),
                      name = "Beats 95% bar") +
  scale_shape_manual(values = c(peak = 17, trough = 25), name = NULL) +
  coord_cartesian(xlim = c(1000, max(ma_df$Distance))) +
  labs(x = "Distance (um)", y = "Sr detrended moving average (ppm)",
       title = "Gr2 Sr prominent troughs") +
  theme_bw()

Mg_fig
Sr_fig