#04_peaks.R
# Purpose: find peaks and troughs with prominence analyses
# Inputs: Gr2_cov$Mg25_detrended_ma, Gr2_cov$Sr88_detrended_ma
# Outputs: Mg_peaks, Sr_prominent

#finding peaks
#sig: signal (moving-average)
#dist: distances
#label: name output rows

get_prominences <- function(sig, dist, label = NA) {
  ok <- !is.na(sig) 
  d  <- data.frame(Distance = dist[ok], v = sig[ok])
  n  <- nrow(d)
  out <- list()
  
  # ok: true for each point that isn't NA.
  # d: table of real points, with columns Distance and v
  # n:  number of valid points.
  # out: box for peak and trough table.
  
  #removes NA points, out results box
  
  for (dir in c(1, -1)) {            
    y <- dir * d$v
    #peaks and troughs   
    pk <- which(y[2:(n - 1)] >  y[1:(n - 2)] &
                  y[2:(n - 1)] >= y[3:n]) + 1 #finding small peaks
    
    prom <- numeric(length(pk))
    
    # dir: 1 for the peaks and −1 for the troughs 
    # y: signal
    # pk: row numbers of every peak in y.
    # prom: prominence of each peak
    
    for (j in seq_along(pk)) {
      i <- pk[j]
      h <- y[i]
      
      left_higher <- which(y[1:(i - 1)] > h)
      l_start     <- if (length(left_higher)) max(left_higher) else 1
      left_min    <- min(y[l_start:i]) #check intensity to left
      
      right_higher <- which(y[(i + 1):n] > h)
      r_end        <- if (length(right_higher)) i + min(right_higher) else n
      right_min    <- min(y[i:r_end]) #check intensity to right
      
      prom[j] <- h - max(left_min, right_min) #high point - low point
    }
    
    out[[as.character(dir)]] <- data.frame(
      element       = label,
      type          = if (dir == 1) "peak" else "trough",
      Distance = d$Distance[pk],
      height        = d$v[pk],          
      prominence    = prom
    ) #store data
  }
  
  do.call(rbind, out)
}

# j: counting peaks 
# i:row number of peak
# h: height of peak
# left_higher:rows to the left that are higher than peak
# l_start: stopping point to left (highest point)
# left_min: lowest value btwn l_start and peak
# right_higher, r_end, right_min: same but for right

#prominence 
elements_ma <- c("Mg25_detrended_ma", "Sr88_detrended_ma") #combining for one run

ext_all_ma <- list(
  Mg25_detrended_ma = get_prominences(Gr2_cov$Mg25_detrended_ma, Gr2_cov$Distance, label = "Mg25_detrended_ma"),
  Sr88_detrended_ma = get_prominences(Gr2_cov$Sr88_detrended_ma, Gr2_cov$Distance, label = "Sr88_detrended_ma")
)

## Sensitivity filter
#can't start until after 1000 um 

prom_factor <- 1
min_sep     <- 20
min_dist    <- 1000

#ext: table from get_prominences
#sd_el: sd of moving average
filter_extrema <- function(ext, sd_el, types = c("peak", "trough")) {
  ext <- ext[ext$Distance >= min_dist, ]
  kept <- lapply(types, function(tp) {
    df   <- ext[ext$type == tp & ext$prominence > prom_factor * sd_el, ]
    df   <- df[order(-df$prominence), ]
    keep <- rep(TRUE, nrow(df))
    for (i in seq_len(nrow(df))) {
      if (!keep[i]) next
      close <- abs(df$Distance - df$Distance[i]) < min_sep
      close[1:i] <- FALSE
      keep[close] <- FALSE
    }
    df[keep, ]
  })
  out <- do.call(rbind, kept)
  rownames(out) <- NULL
  out
}

#make a csv table maybe#######

Mg_peaks <- filter_extrema(ext_all_ma[["Mg25_detrended_ma"]],
                           sd(Gr2_cov$Mg25_detrended_ma, na.rm = TRUE),
                           types = "peak")

Sr_prominent <- filter_extrema(ext_all_ma[["Sr88_detrended_ma"]],
                               sd(Gr2_cov$Sr88_detrended_ma, na.rm = TRUE),
                               types = "trough")