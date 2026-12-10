#05_bootstrap.R
#Purpose: bootstrapping shuffled blocks of 150
#Inputs: Gr2_cov$Mg25_detrended_ma, Gr2_cov$Sr88_detrended_ma
#Outputs: Mg_peaks, Sr_prominent, "gr2_results.rds"

#Generate completely fake data with the same stickiness
#and same variability as yours, but with no real signal at all
#Smooth it the same way
#Find the biggest peak (or trough) and record its prominence

# shuffle noise in chunks of 150
shuffle_blocks <- function(e, blk = 150) {
  starts <- sample(1:(length(e) - blk + 1), ceiling(length(e) / blk), replace = TRUE)
  unlist(lapply(starts, function(s) e[s:(s + blk - 1)]))[seq_along(e)]
}

#signal and noise 
#start with Mg
k   <- 150 #window
d   <- Gr2_cov$Mg25_detrended #detrended residuals are a variable               
x   <- Gr2_cov$Distance #distance variable
sig <- zoo::rollmean(d, k = k, fill = NA, align = "center") 
#150 moving average around a point 

keep   <- !is.na(sig)    # drop ends where the average is NA
d      <- d[keep] #Mg data
x      <- x[keep] #distance
signal <- sig[keep]
noise  <- d - signal #jitter

#bootstrap begins
set.seed(123)

#bootstrap Mg
#1000 runs
boot_Mg <- replicate(1000, {
  ma_b <- zoo::rollmean(signal + shuffle_blocks(noise), k = k,
                        fill = NA, align = "center")
#smooth real Mg data + reshuffled noise
  ok   <- !is.na(ma_b)
#only non NA points
  pr   <- get_prominences(ma_b[ok], x[ok], label = "Mg25_detrended_ma")
  pr[pr$type == "peak", ]
#all the bumps in the real smoothed curve + reshuffled noise, keep only peaks 
#one row per real Mg peak
}, simplify = FALSE)

#fake noise test 
#Mg first
d <- Gr2_cov$Mg25_detrended                    
x <- Gr2_cov$Distance 

# how "sticky" are your data
#how related are they to the adjacent point
phi <- ar(d, order.max = 1, aic = FALSE)$ar

#1000 fake datasets
fake_max <- replicate(1000, {
  fake <- arima.sim(list(ar = phi), n = length(d),
                    sd = sd(d) * sqrt(1 - phi^2))
#random numbers with the same length, stickiness, and wiggle size 
  ma_f <- zoo::rollmean(fake, k = k, fill = NA, align = "center")
  ok   <- !is.na(ma_f)
#moving average with dropped NAs at end
  pr   <- get_prominences(ma_f[ok], x[ok], label = "fake")
  pr   <- pr[pr$type == "peak", ]
#find dips and measure them
  if (nrow(pr) == 0) NA else max(pr$prominence, na.rm = TRUE)
})
#record biggest dips 

bar <- quantile(fake_max, 0.95, na.rm = TRUE)
sum(is.na(fake_max))
#how many fake Mg runs have no peaks

#Sr signal and noise

d_Sr   <- Gr2_cov$Sr88_detrended #detrended series
x_Sr   <- Gr2_cov$Distance 
sig_Sr <- zoo::rollmean(d_Sr, k = k, fill = NA, align = "center") 
#150 moving average

#same as mg
keep_Sr   <- !is.na(sig_Sr)
d_Sr_k    <- d_Sr[keep_Sr]
x_Sr_k    <- x_Sr[keep_Sr]
signal_Sr <- sig_Sr[keep_Sr]
noise_Sr  <- d_Sr_k - signal_Sr

#Sr bootstrap
boot_Sr <- replicate(1000, {
  ma_b <- zoo::rollmean(signal_Sr + shuffle_blocks(noise_Sr), k = k,
                        fill = NA, align = "center")
  ok   <- !is.na(ma_b)
  pr   <- get_prominences(ma_b[ok], x_Sr_k[ok], label = "Sr88_detrended_ma")
  pr[pr$type == "trough", ]
}, simplify = FALSE)

#Sr fake noise test 
phi_Sr <- ar(d_Sr, order.max = 1, aic = FALSE)$ar #stickiness

#1000 fake datasets
fake_max_Sr <- replicate(1000, {
  fake <- arima.sim(list(ar = phi_Sr), n = length(d_Sr),
                    sd = sd(d_Sr) * sqrt(1 - phi_Sr^2))
#random numbers with the same length, stickiness, and wiggle size 
  ma_f <- zoo::rollmean(fake, k = k, fill = NA, align = "center")
  ok   <- !is.na(ma_f)
#moving average with dropped NAs at end
  pr   <- get_prominences(ma_f[ok], x_Sr[ok], label = "fake")
  pr   <- pr[pr$type == "trough", ]
#find dips and measure them
  if (nrow(pr) == 0) NA else max(pr$prominence, na.rm = TRUE)
})
#record biggest dips 

bar_Sr <- quantile(fake_max_Sr, 0.95, na.rm = TRUE)
sum(is.na(fake_max_Sr))  

x <- Gr2_cov$Distance

#Mg
ma_Mg <- zoo::rollmean(Gr2_cov$Mg25_detrended, k = k, fill = NA, align = "center")
ok_Mg <- !is.na(ma_Mg)

p_Mg <- as.data.frame(get_prominences(ma_Mg[ok_Mg], x[ok_Mg], label = "Mg25_detrended_ma"))
#table for mg results
p_Mg <- p_Mg[p_Mg$type == "peak", ]
p_Mg$p_value     <- sapply(p_Mg$prominence, function(p) mean(fake_max >= p, na.rm = TRUE))
p_Mg$bar_95      <- as.numeric(bar)
p_Mg$significant <- p_Mg$prominence > p_Mg$bar_95
p_Mg$elem        <- "Mg25"
p_Mg$sd_thr      <- sd(ma_Mg, na.rm = TRUE)
#add p-values, 95% cutoff of fake noise test, significance results, label, and sd

#Sr
ma_Sr <- zoo::rollmean(Gr2_cov$Sr88_detrended, k = k, fill = NA, align = "center")
ok_Sr <- !is.na(ma_Sr)

p_Sr <- as.data.frame(get_prominences(ma_Sr[ok_Sr], x[ok_Sr], label = "Sr88_detrended_ma"))
p_Sr <- p_Sr[p_Sr$type == "trough", ]
p_Sr$p_value     <- sapply(p_Sr$prominence, function(p) mean(fake_max_Sr >= p, na.rm = TRUE))
p_Sr$bar_95      <- as.numeric(bar_Sr)
p_Sr$significant <- p_Sr$prominence > p_Sr$bar_95
p_Sr$elem        <- "Sr88"
p_Sr$sd_thr      <- sd(ma_Sr, na.rm = TRUE)

## combine and trim
p_all   <- rbind(p_Mg, p_Sr)
p_clean <- p_all[p_all$Distance >= 1000 & p_all$prominence > p_all$sd_thr, ]
#ignore under 1000 distance
#does the feature stand out more than 1 SD away
p_clean$p_label <- ifelse(p_clean$p_value == 0, "<0.001", format(p_clean$p_value))
#readable p value

mu_Mg <- mean(fitted(fit_Mg), na.rm = TRUE)
mu_Sr <- mean(fitted(fit_Sr), na.rm = TRUE)
p_clean$height_ppm <- p_clean$height + ifelse(p_clean$elem == "Mg25", mu_Mg, mu_Sr)
#convert back to ppm

p_clean <- p_clean[order(p_clean$elem, p_clean$Distance),
                   c("elem", "type", "Distance", "height", "height_ppm",
                     "prominence", "p_label", "significant")]
#clean and organize the table 

#bootstrap uncertainty for each observed feature
tol <- 50   

#empty columns
p_clean$prom_lo   <- NA_real_
p_clean$prom_hi   <- NA_real_
p_clean$found_pct <- NA_real_

#minimum size a peak is to count
#1 SD away
thr <- c(Mg25 = sd(ma_Mg, na.rm = TRUE), Sr88 = sd(ma_Sr, na.rm = TRUE))

for (r in seq_len(nrow(p_clean))) {   #loop through table, one peak at a time
  bl <- if (p_clean$elem[r] == "Mg25") boot_Mg else boot_Sr #right type of bootstraps
  th <- unname(thr[p_clean$elem[r]])  #same 1 SD threshold the observed features passed
  
#Look at runkeep only peaks that are within 50 µm of your real peak and bigger 
#than the threshold.
  pr <- sapply(bl, function(b) {
    near <- b[abs(b$Distance - p_clean$Distance[r]) <= tol &
                b$prominence > th, ]
    if (nrow(near) == 0) NA else max(near$prominence)
  })
  
  p_clean$prom_lo[r]   <- quantile(pr, 0.025, na.rm = TRUE) #lower end of error bars
  p_clean$prom_hi[r]   <- quantile(pr, 0.975, na.rm = TRUE) #higher end of error bars
  p_clean$found_pct[r] <- 100 * mean(!is.na(pr))  # % of runs peak appears
}

#save results
saveRDS(list(p_clean = p_clean, x = x,
             ma_Mg = ma_Mg, ok_Mg = ok_Mg,
             ma_Sr = ma_Sr, ok_Sr = ok_Sr,
             mu_Mg = mu_Mg, mu_Sr = mu_Sr,
             gr2_vlines = gr2_vlines),
        "gr2_results.rds")