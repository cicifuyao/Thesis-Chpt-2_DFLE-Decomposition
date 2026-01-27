# 1. SET WORKING DIRECTORY (Modify this line ONLY)
setwd("/pathtoyourfile/Project")

# 2. DEFINE RELATIVE PATHS
# These paths are now relative to the working directory set above
dir_in  <- "Data/dat_trformat"
dir_out <- "Data/data_out_ADL"

# Load necessary library
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table)

# Table 2: Number of state transitions by year and gender
yrs <- c(13, 15, 18)
myr <- sprintf("%02d", as.numeric(yrs))

mineta <- 50
maxeta <- 84
ages <- mineta:maxeta
age_init <- seq(mineta - 10, mineta + 10, 1)
dtout <- rep(list(NA), length(myr))

for (idx in seq_along(myr)) {
  i <- myr[idx]
  
  # Load data using relative path
  tr_file <- paste0("CHARLS_panel_ADL_", i, ".csv")
  dat <- fread(file.path(dir_in, tr_file))
  
  # Subset and rename columns
  tr_format <- setDT(subset(dat, select = c("PB030","RX020","FROM","TO","PB150","PB010","DB040",
                                            "edu","region","edu_mid","edu_high","edu_low","Rural","Urban")))
  names(tr_format) <- c("pid","age","from","to","gender","year","area","edu",
                        "region","edu_mid","edu_high","edu_low","Rural","Urban")
  
  # Create duplicate columns for factor conversion
  tr_format[, from2 := from]
  tr_format[, to2 := to]
  
  # Convert numeric states to factors with labels
  tr_format[, from := factor(from2, levels = c(0, 1, 2), labels = c("Healthy", "Disabled", "Dead"))]
  tr_format[, to := factor(to2, levels = c(0, 1, 2), labels = c("Healthy", "Disabled", "Dead"))]
  
  # Filter: keep records with non-missing target states, exclude starting state "Dead", and remove duplicates
  tr_format <- unique(droplevels(tr_format[complete.cases(to) & tr_format$from != "Dead", ]))
  nsize <- dim(tr_format)[1]
  
  # Calculate frequency table for Females (gender == 2)
  weights_f <- xtabs(~ to + from, data = subset(tr_format, gender == 2))
  weights_f <- as.data.frame(weights_f)
  weights_f$N <- sum(weights_f$Freq) 
  weights_f[, "year"] <- i
  weights_f[, "sex"] <- "F"
  
  # Calculate frequency table for Males (gender == 1)
  weights_m <- xtabs(~ to + from, data = subset(tr_format, gender == 1))
  weights_m <- as.data.frame(weights_m)
  weights_m$N <- sum(weights_m$Freq) 
  weights_m[, "year"] <- i
  weights_m[, "sex"] <- "M"
  
  # Combine results and store in list
  out_combined <- rbind(weights_f, weights_m)
  dtout[[idx]] <- out_combined  
}

# Remove empty elements and combine into a single data.table
non_empty_idx <- sapply(dtout, function(x) !is.null(x) && is.data.frame(x))
out_final <- rbindlist(dtout[non_empty_idx])

# Save output using relative path
write.csv(out_final, file = file.path(dir_out, "descriptive_results_ADL_13_18.csv"), row.names = FALSE)