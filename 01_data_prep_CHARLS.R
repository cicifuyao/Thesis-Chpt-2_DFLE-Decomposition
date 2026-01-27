# ==============================================================================
# CHARLS Data Cleaning
# ==============================================================================

setwd("pathtoyourfile/Project")
library(haven)   
library(dplyr)   
library(stringr)
library(tidyr)  
library(data.table)

# Define the raw data path and output directory
raw_path <- "Data/raw_charls/H_CHARLS_D_Data.dta"
output_dir <- "Data/raw_charls"
if(!dir.exists("Data/dat_trformat")) dir.create("Data/dat_trformat", recursive = TRUE)

# Education Recoding logic from Stata: (1 = 0) (2/4 = 1) (5/10 = 2)
recode_educ <- function(x) {
  case_when(
    x == 1 ~ 0,
    x >= 2 & x <= 4 ~ 1,
    x >= 5 & x <= 10 ~ 2,
    TRUE ~ NA_real_
  )
}

# --- PART 1: PERSONAL DATA (P) ---

process_p_wave <- function(wave, year) {
  # Dynamically set variable names based on wave year
  iwstat <- paste0("r", wave, "iwstat")
  adlab  <- paste0("r", wave, "adlab_c")
  cesd   <- paste0("r", wave, "cesd10")
  weight <- paste0("r", wave, "wtrespb")
  
  df <- read_dta(raw_path)
  
  # Wave-specific filtering logic 
  if(wave == 1) df <- df %>% filter(!!sym(iwstat) != 0)
  if(wave == 2) df <- df %>% filter(!(!!sym(iwstat) %in% c(0, 4, 9)))
  if(wave == 3) df <- df %>% filter(!(!!sym(iwstat) %in% c(0, 4, 6, 9)))
  if(wave == 4) df <- df %>% filter(!(!!sym(iwstat) %in% c(6, 9)))
  
  df %>%
    mutate(
      PB010 = year,
      PB030 = ID,
      PB150 = NA_real_, # Stata sets to missing after generation 
      PE040 = recode_educ(raeduc_c),
      PH010 = case_when(
        !!sym(adlab) == 0 ~ 0,
        !!sym(adlab) >= 1 & !!sym(adlab) <= 6 ~ 1,
        TRUE ~ NA_real_
      ),
      PH020 = case_when(
        !!sym(cesd) >= 0 & !!sym(cesd) <= 9 ~ 0,
        !!sym(cesd) >= 10 & !!sym(cesd) <= 30 ~ 1,
        TRUE ~ NA_real_
      ),
      weight = !!sym(weight)
    ) %>%
    select(PB010, PB030, PB150, PE040, PH010, PH020, weight)
}

# Generate and save wave files 
p11 <- process_p_wave(1, 2011); write_dta(p11, file.path(output_dir, "c11p.dta"))
p13 <- process_p_wave(2, 2013); write_dta(p13, file.path(output_dir, "c13p.dta"))
p15 <- process_p_wave(3, 2015); write_dta(p15, file.path(output_dir, "c15p.dta"))
p18 <- process_p_wave(4, 2018); write_dta(p18, file.path(output_dir, "c18p.dta"))

# Append and assign Province Names 
charls_p <- bind_rows(p11, p13, p15, p18) %>%
  mutate(
    province_code = str_sub(PB030, 1, 2),
    province = recode(province_code,
                      "01"="Yunnan","03"="Fujian","04"="Qinghai","05"="Sichuan","06"="Hebei",
                      "07"="Jiangxi","08"="Xinjiang","09"="Beijing","10"="Neimenggu","11"="Jiangsu",
                      "12"="Chongqing","13"="Gansu","14"="Heilongjiang","15"="Guangdong","16"="Liaoning",
                      "17"="Shanxi","18"="Shanghai","19"="Tianjin","20"="Zhejiang","21"="Jilin",
                      "24"="Guangxi","26"="Anhui","27"="Hubei","28"="Shaanxi","29"="Shandong",
                      "32"="Henan","33"="Hunan","34"="Guizhou", .default = NA_character_)
  )
write_dta(charls_p, file.path(output_dir, "charls_p.dta"))
write.csv(charls_p, file.path(output_dir, "charls_p.csv"), row.names = FALSE)


# --- PART 2: REGISTRATION DATA (R) ---

process_r_wave <- function(wave, year) {
  iwstat <- paste0("r", wave, "iwstat")
  agey   <- paste0("r", wave, "agey")
  
  df <- read_dta(raw_path)
  
  if(wave == 1) df <- df %>% filter(!!sym(iwstat) != 0)
  else if(wave == 4) df <- df %>% filter(!(!!sym(iwstat) %in% c(6, 9)))
  else df <- df %>% filter(!(!!sym(iwstat) %in% c(0, 4, 9)))
  
  df %>%
    mutate(
      RB010 = year,
      RB030 = ID,
      RB150 = case_when(
        wave == 2 & !!sym(iwstat) == 5 ~ 2013, 
        wave >= 3 & !!sym(iwstat) == 5 ~ year, 
        TRUE ~ NA_real_
      ),
      RB110 = ifelse(!is.na(RB150), 6, NA_real_),
      RX020 = !!sym(agey)
    ) %>%
    select(RB010, RB030, RB150, RB110, RX020)
}

r11 <- process_r_wave(1, 2011); write_dta(r11, file.path(output_dir, "c11r.dta"))
r13 <- process_r_wave(2, 2013); write_dta(r13, file.path(output_dir, "c13r.dta"))
r15 <- process_r_wave(3, 2015); write_dta(r15, file.path(output_dir, "c15r.dta"))
r18 <- process_r_wave(4, 2018); write_dta(r18, file.path(output_dir, "c18r.dta"))

# Append and impute missing age based on previous records
charls_r <- bind_rows(r11, r13, r15, r18) %>%
  arrange(RB030, RB010) %>%
  group_by(RB030) %>%
  mutate(
    RX020_prev = lag(RX020),
    year_diff = RB010 - RB150,
    RX020 = ifelse(is.na(RX020) & !is.na(RX020_prev) & !is.na(year_diff), 
                   RX020_prev + year_diff, RX020)
  ) %>%
  select(-RX020_prev, -year_diff) %>%
  ungroup()
write_dta(charls_r, file.path(output_dir, "charls_r.dta"))
write.csv(charls_r, file.path(output_dir, "charls_r.csv"), row.names = FALSE)


# --- PART 3: DEMOGRAPHIC DATA (D) ---

process_d_wave <- function(wave, year) {
  iwstat <- paste0("r", wave, "iwstat")
  hukou  <- paste0("r", wave, "hukou")
  
  df <- read_dta(raw_path)
  
  if(wave == 1) df <- df %>% filter(!!sym(iwstat) != 0)
  else if(wave == 4) df <- df %>% filter(!(!!sym(iwstat) %in% c(6, 9)))
  else df <- df %>% filter(!(!!sym(iwstat) %in% c(0, 4, 9)))
  
  df %>%
    mutate(
      DB010 = year,
      DB030 = ID,
      DB040 = case_when(
        !!sym(hukou) == 1 ~ 1,
        !!sym(hukou) == 2 ~ 2,
        TRUE ~ NA_real_ 
      )
    ) %>%
    select(DB010, DB030, DB040)
}

d11 <- process_d_wave(1, 2011); write_dta(d11, file.path(output_dir, "c11d.dta"))
d13 <- process_d_wave(2, 2013); write_dta(d13, file.path(output_dir, "c13d.dta"))
d15 <- process_d_wave(3, 2015); write_dta(d15, file.path(output_dir, "c15d.dta"))
d18 <- process_d_wave(4, 2018); write_dta(d18, file.path(output_dir, "c18d.dta"))

# Append and carry-forward Hukou status 
charls_d <- bind_rows(d11, d13, d15, d18) %>%
  arrange(DB030, DB010) %>%
  group_by(DB030) %>%
  fill(DB040, .direction = "down") %>%
  ungroup()
write_dta(charls_d, file.path(output_dir, "charls_d.dta"))
write.csv(charls_d, file.path(output_dir, "charls_d.csv"), row.names = FALSE)


source("Code/00_functions.R")
raw_path <- "Data/raw_charls/H_CHARLS_D_Data.dta"


source("Code/00_functions.R")

dir_in <- file.path("Data/raw_charls")

pfile <- paste0("charls_", "p.csv")
dat <- fread(file.path(dir_in, pfile))
dat[, .N, by = PB010]
dat[, IDcount := seq_len(.N), by = PB030]
dat[, IDmax := .N, by = PB030]
datp <- subset(dat, select = c("PB010", "PB030", "PB150", "PE040", "PH010","PH020","IDmax","province","weight"))
# PB010: year, PB030: ID, PB150: gender, PE040: edu, PH010: physical health, PH020: mental health

rfile <- paste0("charls_", "r.csv")
dat <- fread(file.path(dir_in, rfile))
datr <- subset(dat, select = c("RB010","RB030","RB150","RB110","RX020"))
# RB010: year, RB030: ID, RB150: year of death or exit, RB110: death, RX020: age
setnames(datr, c("RB010", "RB030"), c("PB010", "PB030"))
dat[RB110 == 6, PB010D := ifelse(is.na(RB150), RB010, RB150),]

dfile <- paste0("charls_", "d.csv") 
dat <- fread(file.path(dir_in, dfile))
datd <- subset(dat, select = c(DB010, DB030, DB040))
# DB010: year, DB030: ID, DB040: rural / urban
setnames(datd, c("DB010", "DB030"), c("PB010", "PB030"))

dat <- merge(datp,datr, by = c("PB010", "PB030"))
dat <- merge(dat, datd, by = c("PB010", "PB030"))
dat[RB110 == 6 & .N > 1, `:=` (PH010 = 6), by = PB030]
dat[RB110 == 6 & .N > 1, `:=` (PH020 = 6), by = PB030]

#Education
dat[, edu_low := 0]
dat[PE040 == 0, edu_low := 1]
dat[, edu_mid := 0]
dat[PE040 == 1, edu_mid := 1]
dat[, edu_high :=0 ]
dat[PE040 == 2, edu_high := 1]
dat[, edu := NA_real_]
dat[edu_low == 1, edu := 0]
dat[edu_mid == 1, edu := 1]
dat[edu_high == 1, edu := 2]
dat[, edu := factor(edu, levels = c(0, 1, 2), labels = c("low", "mid", "high"))]

# Rural Urban hukou status
table(dat$PB010, dat$DB040)
dat[, region := NA_character_]
dat[DB040 == 1, region := "Rural"]
dat[DB040 == 2, region := "Urban"]
dat[, region := factor(region, levels = c("Rural", "Urban"))]
dat[, Rural := ifelse(region == "Rural", 1, 0)]
dat[, Urban := ifelse(region == "Urban", 1, 0)]

setnames(dat, c("PH010"), c("ADL"))
setnames(dat, c("PH020"), c("CESD"))

#Transition matrix formatting
dat[, FROM := sapply(ADL, function(x) {
  if (x %in% 1)
    1
  else if (x %in% 0)
    0
  else if (x %in% 6)
    2
  else if (is.na(x) == TRUE)
    NA
}),]
setkeyv(dat, c("PB030", "RX020"))
dat[, TO := c(FROM[-1L], NA), by = PB030] 
write_dta(dat, "Data/dat_trformat/charls_panel_ADL.dta")



# 使用相对路径读取
dat <- as.data.table(read_dta("Data/dat_trformat/charls_panel_ADL.dta"))

dat[, PB030 := as.numeric(PB030)]
setorder(dat, PB010, PB030)

cat("Unique individuals initially:", dat[, uniqueN(PB030)], "\n")

# get rid of missing values
dat <- dat[!is.na(RX020)]
dat <- dat[!is.na(ADL)]
dat <- dat[!is.na(edu)]
dat <- dat[!is.na(region)]
dat <- dat[!is.na(weight)]

cat("Unique individuals after cleaning:", dat[, uniqueN(PB030)], "\n")

write_dta(dat, "Data/dat_trformat/charls_panel_ADL.dta")
fwrite(dat, "Data/dat_trformat/charls_panel_ADL.csv")


# --- Subsetting by waves ---

# 2011 & 2013
dat_13 <- dat[PB010 %in% c(2011, 2013)]
dat_13 <- dat_13[, n := .N, by = PB030][n == 2][, n := NULL]
fwrite(dat_13, "Data/dat_trformat/CHARLS_panel_ADL_13.csv")

# 2013 & 2015
dat_15 <- dat[PB010 %in% c(2013, 2015)]
dat_15 <- dat_15[, n := .N, by = PB030][n == 2][, n := NULL]
fwrite(dat_15, "Data/dat_trformat/CHARLS_panel_ADL_15.csv")

# 2015 & 2018
dat_18 <- dat[PB010 %in% c(2015, 2018)]
dat_18 <- dat_18[, n := .N, by = PB030][n == 2][, n := NULL]
fwrite(dat_18, "Data/dat_trformat/CHARLS_panel_ADL_18.csv")