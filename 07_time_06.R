rm(list = ls())

# 1. SET WORKING DIRECTORY (Modify this line ONLY)
setwd("/pathtoyourfile/Project")

# --- 1. Load all necessary libraries ---
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, data.table, readr, VGAM, splines, abind) 

# --- 2. Load custom functions ---
# Path is now relative to the working directory
source("Code/00_functions.R")

transitions <- function(dati_tmp) {
  data_tp <-
    melt(
      setDT(dati_tmp),
      id.vars = c("state", "age"),
      measure.vars = hstatus, 
      variable.name = "state_to",
      value.name = "probs"
    )
  data_tp[, to := paste(age + 1, state_to, sep = "::"), ]
  setnames(data_tp, "state", "from")
  data_tp <-
    merge(transitions.m,
          data_tp[, c("from", "to", "probs"), with = F],
          by = c("from", "to"),
          all.x = T)
  data_tp <- setDT(na.omit(data_tp))
  data_tp
}

# --- 3. Set parameters using relative paths ---
dir_in  <- "Data/dat_trformat"
dir_out <- "Data/data_out_ADL"
mineta  <- 49
maxeta  <- 84
age_init   <- seq(mineta - 10, mineta + 10, 1) 
B          <- 20
N_horiuchi <- 20
age        <- paste(mineta:maxeta)
hstatus    <- c("Healthy", "Disabled")
variables  <- list(age = age, hstatus = hstatus)
tstates    <- levels(interaction(variables, sep = "::"))
transitions.m <- expand.grid(from = tstates, to = tstates)

period_left  <- c("13","15")
period_right <- c("15","18")

# --- 4. Load raw data and prepare stratified lists ---
cat("Loading all raw data...\n")
dat_13_raw <- fread(file.path(dir_in, "CHARLS_panel_ADL_13.csv"))
dat_15_raw <- fread(file.path(dir_in, "CHARLS_panel_ADL_15.csv"))
dat_18_raw <- fread(file.path(dir_in, "CHARLS_panel_ADL_18.csv"))

sub_list_13 <- list(
  sub2 = dat_13_raw[IDmax == 2, ], sub3 = dat_13_raw[IDmax == 3, ], sub4 = dat_13_raw[IDmax == 4, ]
)
sub_list_15 <- list(
  sub2 = dat_15_raw[IDmax == 2, ], sub3 = dat_15_raw[IDmax == 3, ], sub4 = dat_15_raw[IDmax == 4, ]
)
sub_list_18 <- list(
  sub2 = dat_18_raw[IDmax == 2, ], sub3 = dat_18_raw[IDmax == 3, ], sub4 = dat_18_raw[IDmax == 4, ]
)
cat("Data loading and stratification complete.\n")

# --- 5. Core execution: Bootstrap loop ---
cat(sprintf("  -> Starting %d Bootstrap iterations...\n", B))

boot_results_list <- list() 
pb <- txtProgressBar(min = 0, max = B, style = 3)

for (b in 1:B) {
  
  # --- a. Perform sampling for all years ---
  dati_13 <- as.data.frame(rbindlist(lapply(sub_list_13, function(sub) if(nrow(sub)>0) sub[sample(nrow(sub), replace = TRUE), ] else NULL)))
  dati_15 <- as.data.frame(rbindlist(lapply(sub_list_15, function(sub) if(nrow(sub)>0) sub[sample(nrow(sub), replace = TRUE), ] else NULL)))
  dati_18 <- as.data.frame(rbindlist(lapply(sub_list_18, function(sub) if(nrow(sub)>0) sub[sample(nrow(sub), replace = TRUE), ] else NULL)))
  
  # --- b. Define internal function to generate Umat from bootstrap data ---
  generate_umat_from_boot_fx <- function(dati, current_yr, lt_dir) {
    tr_format <- setDT(subset(dati, select = c("PB030","RX020","FROM","TO","PB150","PB010","DB040","edu","region","edu_mid","edu_high","edu_low","Rural","Urban","weight")))
    names(tr_format) <- c("pid","age","from","to","gender","year","area","edu","region","edu_mid","edu_high","edu_low","Rural","Urban","weight")
    tr_format[, from2 := from]; tr_format[, to2 := to]
    tr_format[, from := factor(from2, levels = c(0, 1, 2), labels = c("Healthy", "Disabled", "Dead"))]
    tr_format[, to := factor(to2, levels = c(0, 1, 2), labels = c("Healthy", "Disabled", "Dead"))]
    tr_format <- unique(droplevels(tr_format[complete.cases(to), , ]))
    setkey(tr_format, "pid"); tr_id <- tr_format[J(unique(pid)), mult = "first"] 
    data_m <- droplevels(tr_format[gender == 1]); data_f <- droplevels(tr_format[gender == 2])
    if (nrow(data_m) < 50 || nrow(data_f) < 50) return(NULL) 
    required_levels_from <- c("Healthy", "Disabled", "Dead")
    required_levels_to <- c("Healthy", "Disabled", "Dead")
    data_m$from <- factor(data_m$from, levels = required_levels_from); data_m$to <- factor(data_m$to, levels = required_levels_to)
    data_f$from <- factor(data_f$from, levels = required_levels_from); data_f$to <- factor(data_f$to, levels = required_levels_to)
    if (length(unique(data_m$from)) < 2 || length(unique(data_m$to)) < 2 || 
        length(unique(data_f$from)) < 2 || length(unique(data_f$to)) < 2) { return(NULL) }
    f1 <- formula(to ~ s(age) + from + (edu_high + edu_low) + Urban)
    fit.m <- tryCatch(vgam(f1, family = multinomial(refLevel = "Healthy"), data = data_m, weights = weight, trace = F, control = vgam.control(maxit = 50)), error = function(e) NULL)
    fit.f <- tryCatch(vgam(f1, family = multinomial(refLevel = 1), data = data_f, weights = weight, trace = F, control = vgam.control(maxit = 50)), error = function(e) NULL)
    f2 <- formula(from ~ s(age) + (edu_high + edu_low) + Urban)
    fit.m_weights <- tryCatch(vgam(f2, family = multinomial(refLevel = "Healthy"), data = data_m, weights = weight, trace = F, control = vgam.control(maxit = 50)), error = function(e) NULL)
    fit.f_weights <- tryCatch(vgam(f2, family = multinomial(refLevel = 1), data = data_f, weights = weight, trace = F, control = vgam.control(maxit = 50)), error = function(e) NULL)
    if (is.null(fit.m) || is.null(fit.f) || is.null(fit.m_weights) || is.null(fit.f_weights)) return(NULL)
    age_seq <- paste(mineta:maxeta); hstatus <- c("Healthy", "Disabled"); variables <- list(age = age_seq, hstatus = hstatus); tstates <- levels(interaction(variables, sep = "::")); astates <- c("Dead"); states <- c(tstates, astates)
    tmp_probs <- data.frame(state = tstates); setDT(tmp_probs)[, c("from_state", "age") := tstrsplit(state, "::", fixed = TRUE, keep = c(2, 1), type.convert = TRUE)]; tmp_probs[, from := factor(from_state, levels = hstatus)]
    probs.m <- probs.f <- tmp_probs
    means <- tr_format[, lapply(.SD, function(x) weighted.mean(x, w = weight, na.rm = T)), .SDcols = c("Urban", "edu_low", "edu_high"), by = "gender"]
    if(nrow(means[gender == 1,]) == 0) means <- rbind(means, data.table(gender=1, Urban=0, edu_low=0, edu_high=0))
    if(nrow(means[gender == 2,]) == 0) means <- rbind(means, data.table(gender=2, Urban=0, edu_low=0, edu_high=0))
    probs.m <- cbind(probs.m, means[gender == 1, ]); probs.f <- cbind(probs.f, means[gender == 2, ])
    probs.m$from <- factor(probs.m$from_state, levels=levels(data_m$from)); probs.f$from <- factor(probs.f$from_state, levels=levels(data_f$from))
    probs.m_chn <- cbind(probs.m, tryCatch(predict(fit.m, probs.m, "response"), error=function(e) NULL)); probs.f_chn <- cbind(probs.f, tryCatch(predict(fit.f, probs.f, "response"), error=function(e) NULL))
    if(is.null(probs.m_chn$Healthy) || is.null(probs.f_chn$Healthy)) return(NULL) 
    means.m <- cbind(age = 49:84, means[gender == 1, ]); means.f <- cbind(age = 49:84, means[gender == 2, ])
    weights_m <- cbind(means.m, predict(fit.m_weights, means.m, "response"))[, c("age", "Healthy", "Disabled")]; weights_f <- cbind(means.f, predict(fit.f_weights, means.f, "response"))[, c("age", "Healthy", "Disabled")]
    names(weights_m) <- names(weights_f) <- c("age", "w_Healthy", "w_Disabled")
    lt_female <- file.path(lt_dir, paste0("GBD_China_Women_", current_yr, ".csv")); lt_male <- file.path(lt_dir, paste0("GBD_China_Men_", current_yr, ".csv"))
    col_nm <- c("age", "lx", "dx", "qx"); female <- read.csv(lt_female, header=T, col.names = col_nm); male <- read.csv(lt_male, header=T, col.names = col_nm)
    weights_f <- merge(weights_f, female[, c("age", "qx")], by = "age"); weights_m <- merge(weights_m,  male[, c("age", "qx")], by = "age")
    sr_probs.f <- merge(probs.f_chn, weights_f, by = "age"); sr_probs.m <- merge(probs.m_chn, weights_m, by = "age")
    setnames(sr_probs.f,"from_state","from"); sr_probs.f[, surv := (Healthy + Disabled), by = c("from", "age")]; sr_probs.f[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv * w_Disabled)]; sr_probs.f[, from_surv := sum(states_surv), by = "age"]; sr_probs.f[, scaling_surv := from_surv / (1 - qx), ]; sr_probs.f[is.infinite(scaling_surv) | is.na(scaling_surv), scaling_surv := 1]; sr_probs.f[, Healthy := Healthy / scaling_surv, ]; sr_probs.f[, Disabled := Disabled / scaling_surv, ]; sr_probs.f[, surv2 := (Healthy + Disabled), by = c("from", "age")]; sr_probs.f[, scaling_surv2 := 1, ]; sr_probs.f[surv2 > 1, scaling_surv2 := 1 / surv2, ]; sr_probs.f[, Healthy := Healthy * scaling_surv2, ]; sr_probs.f[, Disabled := Disabled * scaling_surv2, ]
    setnames(sr_probs.m,"from_state","from"); sr_probs.m[, surv := (Healthy + Disabled), by = c("from", "age")]; sr_probs.m[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv * w_Disabled)]; sr_probs.m[, from_surv := sum(states_surv), by = "age"]; sr_probs.m[, scaling_surv := from_surv / (1 - qx), ]; sr_probs.m[is.infinite(scaling_surv) | is.na(scaling_surv), scaling_surv := 1]; sr_probs.m[, Healthy := Healthy / scaling_surv, ]; sr_probs.m[, Disabled := Disabled / scaling_surv, ]; sr_probs.m[, surv2 := (Healthy + Disabled), by = c("from", "age")]; sr_probs.m[, scaling_surv2 := 1, ]; sr_probs.m[surv2 > 1, scaling_surv2 := 1 / surv2, ]; sr_probs.m[, Healthy := Healthy * scaling_surv2, ]; sr_probs.m[, Disabled := Disabled * scaling_surv2, ]
    transitions.m <- expand.grid(from = tstates, to = tstates)
    tp_m_chn <- transitions(sr_probs.m)[, geo_edu := "chn"][]; tp_f_chn <- transitions(sr_probs.f)[, geo_edu := "chn"][]
    Umat_m <- dcast(setDT(tp_m_chn[, c("from", "to", "probs")][]), to ~ from, value.var = "probs", drop = FALSE, fill = 0)
    Umat_f <- dcast(setDT(tp_f_chn[, c("from", "to", "probs")][]), to ~ from, value.var = "probs", drop = FALSE, fill = 0)
    Umat_m <- as.matrix(Umat_m, rownames = "to"); Umat_f <- as.matrix(Umat_f, rownames = "to")
    return(list(male = Umat_m, female = Umat_f))
  }
  
  # --- c. Generate all Umat matrices ---
  lt_dir <- "Data/life_tables" 
  Umats_13 <- generate_umat_from_boot_fx(dati_13, "13", lt_dir = lt_dir)
  Umats_15 <- generate_umat_from_boot_fx(dati_15, "15", lt_dir = lt_dir)
  Umats_18 <- generate_umat_from_boot_fx(dati_18, "18", lt_dir = lt_dir)
  
  if (is.null(Umats_13) || is.null(Umats_15) || is.null(Umats_18)) {
    stop(paste("Iteration", b, "failed: Umat generation failed due to insufficient data in sample."))
  }
  
  # --- d. Execute all Horiuchi decompositions ---
  all_decomps <- list()
  for (sexcode in c("m", "f")) {
    sex <- ifelse(sexcode == "m", "male", "female")
    Umat_list <- list("13" = Umats_13[[sex]], "15" = Umats_15[[sex]], "18" = Umats_18[[sex]])
    
    for (p in 1:2) {
      yr_left  <- period_left[p]
      yr_right <- period_right[p]
      Umat_left  <- Umat_list[[yr_left]]
      Umat_right <- Umat_list[[yr_right]]
      
      P_left <- from_U_to_trans_matrix(Umat_left) %>% as.data.frame() %>% complete_partial_Ptibble() %>% select(-HH,-UU)
      P_right <- from_U_to_trans_matrix(Umat_right) %>% as.data.frame() %>% complete_partial_Ptibble() %>% select(-HH,-UU)
      
      if (!is.data.frame(P_left) || !is.data.frame(P_right) || nrow(P_left) != nrow(P_right) || nrow(P_left) == 0) {
        stop(paste("Iteration", b, "failed: P_left or P_right are invalid after generation."))
      }
      
      min_rows <- min(nrow(P_left), nrow(P_right))
      if (nrow(P_left) != nrow(P_right)) {
        P_left <- P_left[1:min_rows, ]
        P_right <- P_right[1:min_rows, ]
      }
      
      cc_result <- horiuchi2(
        func = partial_vec_to_ex, 
        pars1 = P_left %>% partial_Ptibble_to_vec(),
        pars2 = P_right %>% partial_Ptibble_to_vec(),
        N = N_horiuchi 
      ) %>%
        vec_to_partial_Ptibble() %>%
        rownames_to_column("age") %>%
        pivot_longer(-age, names_to = "from_to", values_to = "cc") %>%
        mutate(sex = sex, period_left = yr_left, period_right = yr_right) 
      
      all_decomps[[paste(sex, yr_left, yr_right, sep="_")]] <- cc_result
    }
  }
  
  boot_results_list[[b]] <- all_decomps
  setTxtProgressBar(pb, b)
}
cat("  -> Bootstrap calculation complete.\n")

# --- 9. Final result processing ---
success_rate <- length(boot_results_list) / B * 100
cat(sprintf("  -> Bootstrap Success Rate: %.1f%% (%d / %d)\n", success_rate, length(boot_results_list), B))
if (length(boot_results_list) == 0) {
  stop("All Bootstrap iterations failed. Cannot calculate CI.")
}

# --- 10. Calculate Point Estimates ---
cat("  -> Calculating point estimates...\n") 
point_estimate_list <- list()
for (sexcode in c("m", "f")) {
  for (p in 1:2) {
    sex <- ifelse(sexcode == "m", "male", "female")
    yr_left  <- period_left[p]
    yr_right <- period_right[p]
    
    Umat_left_orig  <- local(get(load(file.path(dir_out, paste0("Umats_ADL_", yr_left, ".rda")))))[[sex]]
    Umat_right_orig <- local(get(load(file.path(dir_out, paste0("Umats_ADL_", yr_right, ".rda")))))[[sex]]
    
    P_left_pe <- from_U_to_trans_matrix(Umat_left_orig) |> as_tibble() |> complete_partial_Ptibble() |> select(-HH,-UU)
    P_right_pe <- from_U_to_trans_matrix(Umat_right_orig) |> as_tibble() |> complete_partial_Ptibble() |> select(-HH,-UU)
    
    min_rows <- min(nrow(P_left_pe), nrow(P_right_pe))
    if (nrow(P_left_pe) != nrow(P_right_pe)) {
      P_left_pe <- P_left_pe[1:min_rows, ]
      P_right_pe <- P_right_pe[1:min_rows, ]
    }
    
    point_estimate_df <- tryCatch({
      horiuchi2(
        func = partial_vec_to_ex, 
        pars1 = P_left_pe %>% partial_Ptibble_to_vec(),
        pars2 = P_right_pe %>% partial_Ptibble_to_vec(),
        N = N_horiuchi
      ) %>%
        vec_to_partial_Ptibble() %>%
        rownames_to_column("age") %>%
        mutate(age = as.numeric(as.character(age))) %>% 
        pivot_longer(-age, names_to = "from_to", values_to = "point_estimate")
    }, error = function(e) NULL)
    
    if (!is.null(point_estimate_df)) {
      point_estimate_df <- point_estimate_df %>% 
        mutate(sex = sex, period_left = yr_left, period_right = yr_right)
      point_estimate_list[[paste(sex, yr_left, yr_right, sep="_")]] <- point_estimate_df
    }
  }
}
all_point_estimates <- bind_rows(point_estimate_list, .id = "comparison")
cat("  -> Point estimate calculation complete.\n")

# --- 11. Extract and merge Bootstrap results ---
all_boot_ccs <- bind_rows(lapply(boot_results_list, function(iter_result_list) {
  bind_rows(iter_result_list, .id = "comparison")
}), .id = "boot_rep")

# --- 12. Calculate Confidence Intervals ---
confidence_intervals <- all_boot_ccs %>%
  mutate(age = as.numeric(as.character(age))) %>% 
  group_by(comparison, age, from_to) %>%
  summarise(
    lower_ci = quantile(cc, probs = 0.025, na.rm = TRUE),
    upper_ci = quantile(cc, probs = 0.975, na.rm = TRUE),
    .groups = "drop"
  )

# --- 13. Merge Point Estimates and CIs ---
final_results_df <- all_point_estimates %>%
  left_join(confidence_intervals, by = c("comparison", "age", "from_to"))

# --- 14. Save final results ---
output_all_csv_path <- file.path(dir_out, "all_period_decompositions_with_CI.csv")
fwrite(final_results_df, output_all_csv_path)
cat(sprintf("\nAll results (with CI) saved to: %s\n", output_all_csv_path))

# Print preview
print(head(final_results_df))