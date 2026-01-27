# 0. Setup Working Directory (Only change this line)
setwd("pathtoyourfile/Project")

rm(list=ls())

if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, data.table, readr, ggplot2, grid, viridis)

# Source functions using relative path
source("Code/00_functions.R")

# Define common data directory
data_dir <- "Data/data_out_ADL"
all_yrs <- sprintf("%02d", c(13, 15, 18))
expect_ci <- data.frame() 

for (yr in all_yrs){
  # Use file.path for cleaner relative path construction
  expect_yr_path <- file.path(data_dir, paste0("expectancies_ADL_", yr, ".csv"))
  expect_ci_yr_path <- file.path(data_dir, paste0("expectancies_CI_ADL_", yr, ".csv"))
  
  est_data <- read.csv(expect_yr_path, row.names = 1) %>%
    t() %>%
    as.data.frame() %>%
    setNames(c("LE_M","DFLE_M","DLE_M","LE_F","DFLE_F","DLE_F")) %>%
    pivot_longer(everything(), names_to = "ind", values_to = "est")
  
  ci_data <- read.csv(expect_ci_yr_path, row.names = 1) %>%
    setNames(c("LE_M","DFLE_M","DLE_M","LE_F","DFLE_F","DLE_F")) %>%
    mutate(bound = c("low_est", "up_est")) %>%
    pivot_longer(-bound, names_to = "ind", values_to = "value") %>%
    pivot_wider(names_from = bound, values_from = "value")
  
  expect_ci_yr_merged <- full_join(est_data, ci_data, by = "ind")
  
  expect_ci_yr_merged <- expect_ci_yr_merged %>% 
    mutate(
      year = as.numeric(yr) + 2000,
      gender = ifelse(grepl("_F", ind), "Women", "Men"),
      ind = str_sub(ind, end=-3)
    )
  
  expect_ci <- rbind(expect_ci, expect_ci_yr_merged)
}

dfle_data <- expect_ci %>%
  filter(ind == "DFLE") %>%
  select(year, gender, est) %>%
  pivot_wider(names_from = year, values_from = est)

changes <- dfle_data %>%
  mutate(
    change_13_15 = `2015` - `2013`,
    change_15_18 = `2018` - `2015`
  )

viridis_colors <- viridis_pal(begin = 0.2, end = 0.8, option = "D")(2)
men_color <- viridis_colors[1]
women_color <- viridis_colors[2]

# Inset table for visualization
inset_table_df <- tibble(
  ind = "DFLE",
  label = c("Changes in DFLE", "2013-15", "2015-18", 
            sprintf("%+.2f", changes$change_13_15[changes$gender=="Men"]),
            sprintf("%+.2f", changes$change_13_15[changes$gender=="Women"]),
            sprintf("%+.2f", changes$change_15_18[changes$gender=="Men"]),
            sprintf("%+.2f", changes$change_15_18[changes$gender=="Women"])),
  x = c(2014.65, 2013.9, 2015.4, 2013.9, 2013.9, 2015.4, 2015.4), # Centered titles
  y = c(10.5, 8, 8, 6.5, 5, 6.5, 5),
  color = c("black", "black", "black", men_color, women_color, men_color, women_color),
  size = c(6, 6, 6, 6, 6, 6, 6) 
)

inset_background_df <- data.frame(
  ind = "DFLE",
  xmin = 2013.4, xmax = 2015.9, ymin = 4, ymax = 11.5
)

# Plotting DFLE/DLE trends
expect_ci %>% 
  filter(ind %in% c("DFLE","DLE")) %>%
  group_by(year, ind) %>%
  mutate(
    label_position = if_else(est == max(est), -1.5, 2.5) 
  ) %>%
  ungroup() %>%
  ggplot(aes(x=year, y=est, color=gender)) +
  geom_rect(data = inset_background_df, 
            aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax), 
            fill="white", color="white", inherit.aes = FALSE) +
  geom_text(data = inset_table_df, 
            aes(x=x, y=y, label=label, size=size),
            color = inset_table_df$color,
            fontface = "bold", inherit.aes = FALSE) +
  geom_line(linewidth=2.5) +
  geom_point(size=2)+
  geom_text(aes(label = sprintf("%.2f", est), vjust = label_position),
            size = 6, fontface = "bold", show.legend = FALSE) +
  geom_errorbar(aes(ymin=low_est, ymax=up_est), width = 0, linewidth=2.5) +
  facet_grid(cols = vars(ind))+
  theme_bw() +
  theme(text = element_text(size=20))+
  scale_color_viridis_d(begin = 0.2, end = 0.8, option = "D",
                        guide=guide_legend(reverse=TRUE)) +
  scale_size_identity() +
  scale_y_continuous(limits = c(0,30), breaks = seq(0,25,by=5))+
  scale_x_continuous(limits = c(2013,2019), breaks = seq(2013,2019,by=2))+
  labs(x ="Year", y = "Age")+
  ggtitle("Disability-free life expectancy at age 50")+
  theme(axis.text.x = element_text(size=18,face="bold"),
        axis.text.y = element_text(size=18,face="bold"),
        legend.text=element_text(size=18,face="bold"),
        text = element_text(size = 22,face="bold"),
        plot.title = element_text(hjust = 0.5, size=24, face="bold"),
        legend.position = c(0.95, 0.9),
        panel.grid.minor = element_line(color = "grey90", linewidth = 1.2),
        panel.grid.major = element_line(color = "grey90", linewidth = 1.2)) +
  labs(color = "Gender")

# 2.1 Horiuchi Decomposition (Summed)
period_left  <- c("13","15")
period_right <- c("15","18")
decomp_list <- list()

# Initialize decomposition loop
for (sex in c("male", "female")) {
  for (p in 1:2) {
    file.name <- paste0("cc_ADL_", period_left[p], "_", period_right[p], "_", sex, ".rda")
    # Load data using relative path
    dat_in <- local(get(load(file.path(data_dir, file.name)))) |> 
      mutate(gender = ifelse(sex == "male","Men","Women"),
             period = paste0("20", period_left[p], "-20", period_right[p]))
    
    decomp_list[[paste0(sex,p)]] <- dat_in
  }
}

cc_p_attrition_mf_per <- bind_rows(decomp_list)
cc_p_attrition_mf_per <- cc_p_attrition_mf_per[cc_p_attrition_mf_per$age != 0, ]

cc_sum <- cc_p_attrition_mf_per %>%
  group_by(from_to, period, gender) %>%
  summarise(
    cc = sum(cc, na.rm = TRUE),
    .groups = "drop",
  )

cc_total <- cc_sum %>%
  group_by(period, gender) %>%
  summarise(
    from_to = "sum",
    cc = sum(cc, na.rm = TRUE),
    .groups = "drop"
  )

cc_total <- rbind(cc_total, cc_sum) 
cc_total %>%
  mutate(from_to = factor(from_to,
                          levels = c("HU","UH","HD","UD","sum"),
                          labels = c("Disability-Free → With Disability",
                                     "With Disability → Disability-Free",
                                     "Disability-Free → Death",
                                     "With Disability → Death",
                                     "Total"))) %>%
  ggplot(aes(x = from_to, y = cc, fill = from_to))+
  geom_col() +
  geom_text(aes(label = sprintf("%.2f", cc), 
                vjust = if_else(cc > 0, -1, 2)),
            size = 6, fontface = "bold", show.legend = FALSE) +
  facet_grid(cols = vars(factor(period, levels = c("2013-2015", "2015-2018", "2013-2018"))), 
             rows = vars(gender)) +
  scale_y_continuous(limits = c(-0.75, 2.0), breaks = seq(-0.5, 1.5, by=0.5)) +
  scale_fill_manual(values=c("#0a2777","#166e90","#7fcd9f","#deee0c","grey")) +
  geom_hline(yintercept=0) +
  labs(title = "Contributions summed over age in DFLE") +
  guides(fill=guide_legend(nrow=3, byrow=T, reverse=F)) +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size=18, face="bold"),
    axis.title.y = element_blank(),
    legend.text=element_text(size=20, face="bold"),
    legend.title=element_blank(),
    plot.title = element_text(size=24, face="bold", hjust = 0.5),
    text = element_text(size = 22, face="bold"),
    legend.position = "bottom",
    panel.grid.minor = element_line(color = "grey90", linewidth = 1.2),
    panel.grid.major = element_line(color = "grey90", linewidth = 1.2)
  )

# 2.2 Horiuchi Decomposition (By Age)
cc_p_attrition_mf_per  %>%
  mutate(age = as.factor(as.integer(age) + 49),
         from_to = factor(from_to,
                          levels = c("HU","UH","HD","UD"),
                          labels = c("Disability-Free → With Disability",
                                     "With Disability → Disability-Free",
                                     "Disability-Free → Death",
                                     "With Disability → Death"))) %>%
  ggplot(aes(x = age, y = cc, fill = from_to))+
  geom_col()+ 
  facet_grid(cols = vars(factor(period, levels = c("2013-2015", "2015-2018", "2013-2018"))), 
             rows = vars(gender)) +
  scale_x_discrete(breaks = c("50","55","60","65","70","75","80"))+
  scale_y_continuous(limits = c(-0.05, 0.075), breaks = seq(-0.05, 0.10, by=0.05))+
  scale_fill_manual(values=c("#0a2777","#166e90","#7fcd9f","#deee0c"))+
  geom_hline(yintercept=0)+
  labs(x = "Age", title = "Contributions to the change in DFLE of the transitions")+
  guides(fill=guide_legend(nrow=2, byrow=T, reverse=F))+
  theme_bw() +
  theme(axis.text.x = element_text(size=18, face="bold"),
        axis.text.y = element_text(size=18, face="bold"),
        axis.title.y = element_blank(),
        legend.text=element_text(size=20, face="bold"),
        legend.title=element_blank(),
        plot.title = element_text(size=24, face="bold", hjust = 0.5),
        text = element_text(size = 22, face="bold"),
        legend.position = "bottom",
        panel.grid.minor = element_line(color = "grey90", linewidth = 1.2),
        panel.grid.major = element_line(color = "grey90", linewidth = 1.2))


# 3.1 Comparison of GBD qx and Adjusted CHARLS qx
load(file = file.path(data_dir, "Umats_ADL_13.rda"))
Umat_m_13 <- matrices$male
Umat_f_13 <- matrices$female

# Transition probability function
tp_fun <- function(Umat_m, Umat_f){
  tp_m <- as.data.frame(from_U_to_trans_matrix(Umat_m)) %>% 
    rename(DF_DF = HH, DF_WD = HU, WD_WD = UU, WD_DF = UH) %>% 
    mutate(age1 = seq(49,83), age2 = age1+1,
           DF_D = 1-(DF_DF+DF_WD), WD_D = 1-(WD_WD+WD_DF)) %>%
    select(age1, age2, DF_DF, DF_WD, WD_WD, WD_DF, DF_D, WD_D) %>% 
    mutate(gender="Men")
  
  tp_f <- as.data.frame(from_U_to_trans_matrix(Umat_f)) %>% 
    rename(DF_DF = HH, DF_WD = HU, WD_WD = UU, WD_DF = UH) %>% 
    mutate(age1 = seq(49,83), age2 = age1+1,
           DF_D = 1-(DF_DF+DF_WD), WD_D = 1-(WD_WD+WD_DF)) %>% 
    select(age1, age2, DF_DF, DF_WD, WD_WD, WD_DF, DF_D, WD_D) %>% 
    mutate(gender="Women")
  
  rbind(tp_f, tp_m)
}

tp_mf_13 <- tp_fun(Umat_m_13, Umat_f_13) %>% mutate(year=2013)

# Load GBD data via relative path
data_gbd13 <- read.csv("Data/life_tables/China_13.csv") %>%
  mutate(year=case_when(year=="2012"~"2013"))

tp_mf_13 <- tp_mf_13 %>%
  pivot_longer(cols=c("DF_DF","DF_WD","WD_WD","WD_DF","DF_D","WD_D"),
               names_to = "transition", values_to = "probability") %>% 
  mutate(year=as.factor(year),
         transition = factor(transition,
                             levels = c("DF_DF","DF_WD","DF_D","WD_DF","WD_WD","WD_D"),
                             labels = c("Disability-Free → Disability-Free",
                                        "Disability-Free → With Disability",
                                        "Disability-Free → Death",
                                        "With Disability → Disability-Free",
                                        "With Disability → With Disability",
                                        "With Disability → Death")),
         type="CHARLS") %>%
  dplyr::filter(transition %in% c("With Disability → Death", "Disability-Free → Death"))

qx_charls_gbd_13 <- rbind(data_gbd13, tp_mf_13)

qx_charls_gbd_13 %>% 
  dplyr::filter(age1 < 84) %>%
  mutate(transition = factor(transition,
                             levels = c("qx", "With Disability → Death", "Disability-Free → Death"),
                             labels = c("qx from GBD", "With Disability → Death", "Disability-Free → Death"))) %>% 
  ggplot(aes(x = age1, y = probability)) +
  labs(x ="Age", y = "Probability")+
  geom_line(linewidth=1.2, aes(colour = transition, linetype = transition)) +
  facet_grid(cols = vars(gender)) +
  scale_linetype_manual(values=c("solid","twodash", "twodash")) +
  scale_color_manual(values=c("#3d0099","#a366ff","#ff0000"))+ 
  scale_x_continuous(limits = c(50,83), breaks = seq(50,83,by=5))+
  scale_y_continuous(limits = c(0,0.10), breaks = seq(0,0.10,by=0.01))+
  theme_bw() +
  theme(axis.text.x = element_text(size=18,face="bold"),
        axis.text.y = element_text(size=18,face="bold"),
        text = element_text(size = 22,face="bold"),
        strip.text.x = element_text(size = 18),
        legend.title=element_blank(),
        legend.position = c(0.85, 0.9),
        legend.text=element_text(size=20,face="bold"),
        panel.grid.minor = element_line(color = "grey90", linewidth = 1.2),
        panel.grid.major = element_line(color = "grey90", linewidth = 1.2))

# 3.2 Comparison of GBD qx and Unadjusted CHARLS qx
load(file = file.path(data_dir, "Umats_ADL_unadj_13.rda"))
Umat_m_13_unadj <- matrices$male
Umat_f_13_unadj <- matrices$female

tp_mf_13_unadj <- tp_fun(Umat_m_13_unadj, Umat_f_13_unadj) %>% mutate(year=2013)

tp_mf_13_unadj <- tp_mf_13_unadj %>%
  pivot_longer(cols=c("DF_DF","DF_WD","WD_WD","WD_DF","DF_D","WD_D"),
               names_to = "transition", values_to = "probability") %>% 
  mutate(year=as.factor(year),
         transition = factor(transition,
                             levels = c("DF_DF","DF_WD","DF_D","WD_DF","WD_WD","WD_D"),
                             labels = c("Disability-Free → Disability-Free",
                                        "Disability-Free → With Disability",
                                        "Disability-Free → Death",
                                        "With Disability → Disability-Free",
                                        "With Disability → With Disability",
                                        "With Disability → Death")),
         type="CHARLS") %>%
  dplyr::filter(transition %in% c("With Disability → Death", "Disability-Free → Death"))

qx_charls_unadj_gbd_13 <- rbind(data_gbd13, tp_mf_13_unadj)

qx_charls_unadj_gbd_13 %>% 
  dplyr::filter(age1 < 84) %>% 
  mutate(transition = factor(transition,
                             levels = c("qx", "With Disability → Death", "Disability-Free → Death"),
                             labels = c("qx from GBD", "With Disability → Death", "Disability-Free → Death"))) %>% 
  ggplot(aes(x = age1, y = probability)) +
  labs(x ="Age", y = "Probability")+
  geom_line(linewidth=1.2, aes(colour = transition, linetype = transition)) +
  facet_grid(cols = vars(gender)) +
  scale_linetype_manual(values=c("solid","twodash", "twodash"))+
  scale_color_manual(values=c("#3d0099","#a366ff","#ff0000"))+ 
  scale_x_continuous(limits = c(50,83), breaks = seq(50,83,by=5))+
  scale_y_continuous(limits = c(0,0.10), breaks = seq(0,0.10,by=0.01))+
  theme_bw() +
  theme(axis.text.x = element_text(size=18, face="bold"),
        axis.text.y = element_text(size=18, face="bold"),
        text = element_text(size = 22, face="bold"),
        strip.text.x = element_text(size = 18),
        legend.title=element_blank(),
        legend.position = c(0.85, 0.9),
        legend.text=element_text(size=18, face="bold"),
        panel.grid.minor = element_line(color = "grey90", linewidth = 1.2),
        panel.grid.major = element_line(color = "grey90", linewidth = 1.2))


# 4. Transition Probabilities by Period
tp_gender_year <- function(Umat_m, Umat_f, year){
  tp_m <- as.data.frame(from_U_to_trans_matrix(Umat_m)) %>% 
    rename(DF_DF = HH, DF_WD = HU, WD_WD = UU, WD_DF = UH) %>% 
    mutate(age1 = seq(49,83), age2 = age1+1,
           DF_D = 1-(DF_DF+DF_WD), WD_D = 1-(WD_WD+WD_DF)) %>% 
    select(age1, age2, DF_DF, DF_WD, WD_WD, WD_DF, DF_D, WD_D) %>% 
    mutate(gender="Men")
  
  tp_f <- as.data.frame(from_U_to_trans_matrix(Umat_f)) %>% 
    rename(DF_DF = HH, DF_WD = HU, WD_WD = UU, WD_DF = UH) %>% 
    mutate(age1 = seq(49,83), age2 = age1+1,
           DF_D = 1-(DF_DF+DF_WD), WD_D = 1-(WD_WD+WD_DF)) %>% 
    select(age1, age2, DF_DF, DF_WD, WD_WD, WD_DF, DF_D, WD_D)%>% 
    mutate(gender="Women")
  
  tp_mf <- rbind(tp_f, tp_m)
  tp_mf_y <- cbind(tp_mf, year = rep(year, nrow(tp_mf)))
  
  tp_mf_y <- tp_mf_y %>%
    pivot_longer(cols=c("DF_DF","DF_WD","WD_WD","WD_DF","DF_D","WD_D"),
                 names_to = "transition", values_to = "probability") %>% 
    mutate(year=as.factor(year),
           transition = factor(transition,
                               levels = c("DF_DF","DF_WD","DF_D","WD_WD","WD_DF","WD_D"),
                               labels = c("Disability-Free →\nDisability-Free",
                                          "Disability-Free →\nWith Disability",
                                          "Disability-Free →\nDeath",
                                          "With Disability →\nWith Disability",
                                          "With Disability →\nDisability-Free",
                                          "With Disability →\nDeath"))) %>%
    dplyr::filter(!transition %in% c("With Disability ->\n Death", "Disability-Free ->\n Death"))
  return(tp_mf_y)
}

tp_mf_y <- NULL
for (yr in all_yrs){
  # Reading CSV and RDA via relative paths
  load(file.path(data_dir, paste0("Umats_ADL_", yr, ".rda")))
  Umat_yr_m <- matrices$male
  Umat_yr_f <- matrices$female
  
  tp_mf_y_yr <- as.data.frame(tp_gender_year(Umat_m=Umat_yr_m, Umat_f=Umat_yr_f, year=yr))
  tp_mf_y <- rbind(tp_mf_y, tp_mf_y_yr)
}

tp_mf_y <- tp_mf_y[tp_mf_y$age1 != 49, ]

tp_mf_y %>%
  ggplot(aes(x = age1, y = probability)) +
  geom_line(linewidth=0.8, aes(color = year)) + 
  facet_grid(rows=vars(transition), cols=vars(gender))+
  scale_colour_viridis_d(option="B", direction=1, begin=0, end=1)+
  scale_x_continuous(breaks = seq(50, 85, by=5))+
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by=0.25))+
  theme_bw() +
  theme(text = element_text(size=18),
        strip.text.y = element_text(size = 10),
        plot.title = element_text(hjust = 0.5, size=24, face="bold"),
        legend.text = element_text(size=18))+
  labs(x ="Age", y = "Probability", color = "Year")+
  ggtitle("Transition probabilities")