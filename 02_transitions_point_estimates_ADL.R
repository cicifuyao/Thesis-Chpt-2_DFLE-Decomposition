rm(list=ls())

# ==========================================
# SET WORKING DIRECTORY HERE
# ==========================================
base_dir <- "/pathtoyourfile/Project"
setwd(base_dir)
# ==========================================

# Load functions
source("Code/00_functions.R")

# Estimate transition probabilities between Healthy, Disabled, and Dead states using 2011-2018 CHARLS data
# Survival probabilities are matched and corrected using Global Burden of Disease (GBD) data from 2012, 2014, and 2017

all_yrs <- sprintf("%02d", c(13, 15, 18))
mineta <- 49
maxeta <- 84

# Define age range and generate initial age sequence
age_init <- seq(mineta - 10, mineta + 10, 1) 

dir_in <- file.path("Data/dat_trformat")
dir_out <- file.path("Data/data_out_ADL")

# Create output directory if it doesn't exist
if(!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)

for (yr in all_yrs) {
  tr_file <- paste0("CHARLS_panel_ADL_", yr, ".csv")
  dat <- fread(file.path(dir_in, tr_file))
  
  tr_format <-
    setDT(subset(
      dat,
      select = c(
        "PB030", "RX020", "FROM", "TO", "PB150", "PB010", "DB040",
        "edu", "region", "edu_mid", "edu_high", "edu_low", "Rural", "Urban", "weight"
      )
    ))
  
  names(tr_format) <-
    c(
      "pid", "age", "from", "to", "gender", "year", "area",
      "edu", "region", "edu_mid", "edu_high", "edu_low", "Rural", "Urban", "weight"
    )
  
  # Create backup columns for transition states
  tr_format[, from2 := from, ]
  tr_format[, to2 := to, ]
  
  # Recode numeric states to factors with descriptive labels
  tr_format[, from := factor(
    from2,
    levels = c(0, 1, 2),
    labels = c("Healthy", "Disabled", "Dead")
  ), ]
  tr_format[, to := factor(to2,
                           levels = c(0, 1, 2),
                           labels = c("Healthy", "Disabled", "Dead")), ]
  
  # Remove missing cases and drop unused levels
  tr_format <- unique(droplevels(tr_format[complete.cases(to), , ]))
  setkey(tr_format, "pid")
  
  # Keep the first record for each ID
  tr_id <- tr_format[J(unique(pid)), mult = "first"]
  
  # Formula to predict target state 'to'
  f1 <- formula(to ~  s(age) + from  + (edu_high + edu_low) + Urban)
  
  # Fit multinomial logistic regression (VGAM) for Males (gender == 1)
  # Reference level 1 corresponds to 'Healthy'
  fit.m <- vgam(
    f1,
    family = multinomial(refLevel = 1),
    data = droplevels(tr_format[tr_format$gender == 1, ]),
    weights = weight,
    trace = T,
    control = vgam.control(maxit = 50)
  )
  
  # Fit VGAM for Females (gender == 2)
  fit.f <- vgam(
    f1,
    family = multinomial(refLevel = 1),
    data = droplevels(tr_format[tr_format$gender == 2, ]),
    weights = weight,
    trace = T,
    control = vgam.control(maxit = 50)
  )
  
  setkey(tr_format, "pid")
  tr_id <- droplevels(tr_format[J(unique(pid)), mult = "first"])
  
  # Estimate smooth prevalence for reweighting transitions based on external life tables
  # Formula for correction model
  f2 <- formula(from ~  s(age) + (edu_high + edu_low) + Urban)
  
  fit.m_weights <- vgam(
    f2,
    family = multinomial(refLevel = 1),
    data = droplevels(tr_format[tr_format$gender == 1, ]),
    weights = weight,
    trace = T,
    control = vgam.control(maxit = 50)
  )
  
  fit.f_weights <- vgam(
    f2,
    family = multinomial(refLevel = 1),
    data = droplevels(tr_format[tr_format$gender == 2, ]),
    weights = weight,
    trace = T,
    control = vgam.control(maxit = 50)
  )
  
  # Generate age sequence as character vector
  age <- paste(mineta:maxeta)
  hstatus <- c("Healthy", "Disabled")
  variables <- list(age = age, hstatus = hstatus)
  
  # Generate all possible interaction states (e.g., "50::Healthy")
  tstates <- levels(interaction(variables, sep = "::"))
  astates <- c("Dead")
  states <- c(tstates, astates)
  
  # Split interaction strings back into 'from' and 'age' columns
  tmp_probs <- data.frame(state = tstates)
  setDT(tmp_probs)[, c("from", "age") := tstrsplit(
    state, "::", fixed = TRUE, keep = c(2, 1), type.convert = TRUE
  ), ]
  tmp_probs[, from := as.factor(from), ]
  
  probs.m <- probs.f <- tmp_probs
  
  # Calculate weighted means for covariates by gender
  means <- tr_format[, lapply(.SD, function(x) weighted.mean(x, w = weight, na.rm = T)), 
                     .SDcols = c("Urban", "edu_low", "edu_high"), by = "gender"]
  
  # Add mean covariate information to prediction dataframes
  probs.m <- cbind(probs.m, means[gender == 1, ])
  probs.f <- cbind(probs.f, means[gender == 2, ])
  
  # Predict transition probabilities (returned as response/probabilities)
  probs.m_chn <- cbind(probs.m, predict(fit.m, probs.m, "response"))
  probs.f_chn <- cbind(probs.f, predict(fit.f, probs.f, "response"))
  
  means.m <- cbind(age = 49:84, means[gender == 1, ])
  means.f <- cbind(age = 49:84, means[gender == 2, ])
  
  # Life Table Correction: Predict healthy distribution
  weights_m <- cbind(means.m, predict(fit.m_weights, means.m, "response"))[, c("age", "Healthy", "Disabled")]
  weights_f <- cbind(means.f, predict(fit.f_weights, means.f, "response"))[, c("age", "Healthy", "Disabled")]
  
  names(weights_m) <- names(weights_f) <- c("age", "w_Healthy", "w_Disabled")
  
  # Load external GBD life tables
  lt_female <- file.path("Data/life_tables", paste0("GBD_China_Women_", yr, ".csv"))
  lt_male  <- file.path("Data/life_tables", paste0("GBD_China_Men_", yr, ".csv"))
  col_nm <- c("age", "lx", "dx", "qx")
  
  female <- read.csv(lt_female, header = T, col.names = col_nm)
  male <- read.csv(lt_male, header = T, col.names = col_nm)
  
  # Merge health distribution with life table mortality (qx)
  weights_f <- merge(weights_f, female[, c("age", "qx")], by = "age")
  weights_m <- merge(weights_m, male[, c("age", "qx")], by = "age")
  
  # Merge health distribution with transition probabilities
  sr_probs.f <- merge(probs.f_chn, weights_f, by = "age")
  sr_probs.m <- merge(probs.m_chn, weights_m, by = "age")
  
  # Survival scaling for Females
  sr_probs.f[, surv := (Healthy + Disabled), by = c("from", "age")]
  sr_probs.f[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv * w_Disabled)]
  sr_probs.f[, from_surv := sum(states_surv), by = "age"]
  sr_probs.f[, scaling_surv := from_surv / (1 - qx), ]
  sr_probs.f[, Healthy := Healthy / scaling_surv, ]
  sr_probs.f[, Disabled := Disabled / scaling_surv, ]
  
  # Ensure probabilities do not exceed 1
  sr_probs.f[, surv2 := (Healthy + Disabled), by = c("from", "age")]
  sr_probs.f[, scaling_surv2 := 1, ]
  sr_probs.f[surv2 > 1, scaling_surv2 := 1 / surv2, ]
  sr_probs.f[, Healthy := Healthy * scaling_surv2, ]
  sr_probs.f[, Disabled := Disabled * scaling_surv2, ]
  
  # Survival scaling for Males
  sr_probs.m[, surv := (Healthy + Disabled), by = c("from", "age")]
  sr_probs.m[, states_surv := ifelse(from == "Healthy", surv * w_Healthy, surv * w_Disabled)]
  sr_probs.m[, from_surv := sum(states_surv), by = "age"]
  sr_probs.m[, scaling_surv := from_surv / (1 - qx), ]
  sr_probs.m[, Healthy := Healthy / scaling_surv, ]
  sr_probs.m[, Disabled := Disabled / scaling_surv, ]
  
  sr_probs.m[, surv2 := (Healthy + Disabled), by = c("from", "age")]
  sr_probs.m[, scaling_surv2 := 1, ]
  sr_probs.m[surv2 > 1, scaling_surv2 := 1 / surv2, ]
  sr_probs.m[, Healthy := Healthy * scaling_surv2, ]
  sr_probs.m[, Disabled := Disabled * scaling_surv2, ]
  
  # Create empty grid for all possible state transitions
  transitions.m <- expand.grid(from = tstates, to = tstates)
  
  # Helper function to transform transition probabilities into long format
  transitions <- function(dati_tmp) {
    data_tp <- melt(setDT(dati_tmp), id.vars = c("state", "age"), measure.vars = hstatus,
                    variable.name = "state_to", value.name = "probs")
    # Construct target state name for the next year
    data_tp[, to := paste(age + 1, state_to, sep = "::"), ]
    setnames(data_tp, "state", "from")
    # Merge with grid and remove missing values
    data_tp <- merge(transitions.m, data_tp[, c("from", "to", "probs"), with = F],
                     by = c("from", "to"), all.x = T)
    data_tp <- setDT(na.omit(data_tp))
  }
  
  tp_m_chn <- transitions(sr_probs.m)[, geo_edu := "chn"][]
  tp_f_chn <- transitions(sr_probs.f)[, geo_edu := "chn"][]
  
  # Cast transition data into Matrix format (U-matrix)
  Umat_m <- dcast(setDT(tp_m_chn[, c("from", "to", "probs")][]), to ~ from,
                  value.var = "probs", drop = FALSE, fill = 0)
  Umat_f <- dcast(setDT(tp_f_chn[, c("from", "to", "probs")][]), to ~ from,
                  value.var = "probs", drop = FALSE, fill = 0)
  
  Umat_m <- as.matrix(Umat_m, rownames = "to")
  Umat_f <- as.matrix(Umat_f, rownames = "to")
  
  # Calculate fundamental matrix (N = (I - U)^-1) representing time spent in states
  Fmat <- function(Umat) {
    solve(diag(1, nrow(Umat)) - Umat)
  }
  
  # Function to calculate expectancy from a specific starting state
  Expect <- function(Umat, eta_state) {
    N      <- Fmat(Umat) 
    expect <- sum(N[, eta_state]) - 1
    expect
  }
  
  NM <- Fmat(Umat_m)
  NF <- Fmat(Umat_f)
  
  # Calculate initial weights based on starting age
  weights_f <- prop.table(xtabs(weight ~ from, data = subset(tr_id, age %in% age_init & gender == 2)))
  weights_f <- as.numeric(weights_f)
  weights_m <- prop.table(xtabs(weight ~ from, data = subset(tr_id, age %in% age_init & gender == 1)))
  weights_m <- as.numeric(weights_m)
  
  # Calculate Life Expectancy (LE) starting at age 50
  LE_M  <- Expect(Umat_m, "50::Healthy") * weights_m[1] + Expect(Umat_m, "50::Disabled") * weights_m[2]
  LE_F  <- Expect(Umat_f, "50::Healthy") * weights_f[1] + Expect(Umat_f, "50::Disabled") * weights_f[2]
  
  # Calculate Disability-free Life Expectancy (HLE) and Disability Life Expectancy (DLE)
  DLE_M <- sum(c(sum(NM[rownames(NM) %like% "Disabled", "50::Healthy"]), 
                 sum(NM[rownames(NM) %like% "Disabled", "50::Disabled"]) - 1) * weights_m)
  HLE_M <- sum(c(sum(NM[rownames(NM) %like% "Healthy", "50::Healthy"]) - 1, 
                 sum(NM[rownames(NM) %like% "Healthy", "50::Disabled"])) * weights_m)
  
  DLE_F <- sum(c(sum(NF[rownames(NF) %like% "Disabled", "50::Healthy"]), 
                 sum(NF[rownames(NF) %like% "Disabled", "50::Disabled"]) - 1) * weights_f)
  HLE_F <- sum(c(sum(NF[rownames(NF) %like% "Healthy", "50::Healthy"]) - 1, 
                 sum(NF[rownames(NF) %like% "Healthy", "50::Disabled"])) * weights_f)
  
  # Aggregate results
  charlschina <- c(LE_M, HLE_M, DLE_M, LE_F, HLE_F, DLE_F)
  names(charlschina) <- c("LE_M", "HLE_M", "DLE_M", "LE_F", "HLE_F", "DLE_F")
  
  # Save expectancy results and transition matrices
  write.csv(charlschina, file = file.path(dir_out, paste0("expectancies_ADL_", yr, ".csv")))
  matrices <- list(female = Umat_f, male = Umat_m)
  save(matrices, file = file.path(dir_out, paste0("Umats_ADL_", yr, ".rda")))
  write.csv(matrices, file = file.path(dir_out, paste0("Umats_ADL_", yr, ".csv")))
}