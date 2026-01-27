# --- 1. SET WORKING DIRECTORY (Modify this line ONLY) ---
setwd("/pathtoyourfile/Project")

# --- 2. Load necessary libraries ---
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, data.table, readr, ggplot2, grid, viridis)

# --- 3. Set relative paths ---
dir_out <- "Data/data_out_ADL"
results_file <- file.path(dir_out, "all_period_decompositions_with_CI.csv")

# Check if the result file exists
if (!file.exists(results_file)) {
  stop("Error: Cannot find all_period_decompositions_with_CI.csv. Please run the Bootstrap decomposition script first.")
}
cc_p_attrition_mf_per_raw <- fread(results_file)

# --- 4. Prepare data (matching original script format) ---
cc_p_attrition_mf_per <- cc_p_attrition_mf_per_raw %>%
  mutate(
    gender = ifelse(sex == "male", "Men", "Women"),
    period = case_when(
      grepl("13_15", comparison) ~ "2013-2015",
      grepl("15_18", comparison) ~ "2015-2018",
    )
  ) %>%
  filter(period %in% c("2013-2015", "2015-2018"))

# --- 5. Prepare data for faceting ---

# 5.1 Ensure correct data formatting
plot_data <- cc_p_attrition_mf_per %>%
  mutate(age = as.numeric(as.character(age))) %>%  
  
  # Filter out age == 0 as requested
  filter(age != 0) %>% 
  
  mutate(age_factor = as.factor(age + 49),
         from_to = factor(from_to,
                          levels = c("HU","UH","HD","UD"),
                          labels = c("Disability-Free →\nWith Disability",
                                     "With Disability →\nDisability-Free",
                                     "Disability-Free →\nDeath",
                                     "With Disability →\nDeath"))) 

# --- 5.2 Visualization: Create chart for Men ---

plot_Men <- ggplot(
  plot_data %>% filter(gender == "Men"), # Filter for Men
  aes(x = age_factor, y = point_estimate, group = 1)
) +
  
  # 1. Plot Confidence Interval (Transparent ribbon)
  geom_ribbon(
    aes(
      ymin = lower_ci, 
      ymax = upper_ci,
      fill = from_to
    ),
    alpha = 0.3, 
    show.legend = FALSE
  ) +
  
  # 2. Plot Point Estimates (Black line)
  geom_line(
    color = "black",
    linewidth = 0.8
  ) +
  
  # 3. Create 4x2 Facet Grid (from_to x period)
  facet_grid(
    rows = vars(from_to), 
    cols = vars(factor(period, levels = c("2013-2015", "2015-2018")))
  ) +
  
  # Formatting
  scale_x_discrete(breaks = c("50","55","60","65","70","75","80")) +
  scale_y_continuous(limits = c(-0.05, 0.075), 
                     breaks = seq(-0.05, 0.10, by=0.05),
                     labels = function(x) sprintf("%.2f", x)) +
  scale_fill_manual(values=c("#0a2777","#166e90","#7fcd9f","#deee0c")) +
  geom_hline(yintercept=0) +
  
  # Update titles
  labs(x = "Age", title = "Men: Contributions to the change in DFLE (with 95% CI)") +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(size=18,face="bold"),
    axis.text.y = element_text(size=18,face="bold"),
    axis.title.y = element_blank(),
    legend.position = "none", 
    plot.title = element_text(size=24, face="bold",hjust = 0.5),
    text = element_text(size = 22,face="bold"),
    panel.grid.minor = element_line(color = "grey90", size = 1.2),
    panel.grid.major = element_line(color = "grey90", size = 1.2),
    strip.text.y = element_text(size = 16, angle = 270, face="bold"), 
    strip.text.x = element_text(size = 18, face="bold"), 
    strip.background = element_rect(fill = "grey90", color = "black")
  )

# --- 5.3 Visualization: Create chart for Women ---

plot_Women <- ggplot(
  plot_data %>% filter(gender == "Women"), # Filter for Women
  aes(x = age_factor, y = point_estimate, group = 1)
) +
  
  # 1. Plot Confidence Interval (Transparent ribbon)
  geom_ribbon(
    aes(
      ymin = lower_ci, 
      ymax = upper_ci,
      fill = from_to
    ),
    alpha = 0.3, 
    show.legend = FALSE
  ) +
  
  # 2. Plot Point Estimates (Black line)
  geom_line(
    color = "black",
    linewidth = 0.8
  ) +
  
  # 3. Create 4x2 Facet Grid (from_to x period)
  facet_grid(
    rows = vars(from_to), 
    cols = vars(factor(period, levels = c("2013-2015", "2015-2018")))
  ) +
  
  # Formatting
  scale_x_discrete(breaks = c("50","55","60","65","70","75","80")) +
  scale_y_continuous(limits = c(-0.05, 0.075), 
                     breaks = seq(-0.05, 0.10, by=0.05),
                     labels = function(x) sprintf("%.2f", x)) +
  scale_fill_manual(values=c("#0a2777","#166e90","#7fcd9f","#deee0c")) +
  geom_hline(yintercept=0) +
  
  # Update titles
  labs(x = "Age", title = "Women: Contributions to the change in DFLE (with 95% CI)") +
  
  theme_bw() +
  theme(
    axis.text.x = element_text(size=18,face="bold"),
    axis.text.y = element_text(size=18,face="bold"),
    axis.title.y = element_blank(),
    legend.position = "none", 
    plot.title = element_text(size=24, face="bold",hjust = 0.5),
    text = element_text(size = 22,face="bold"),
    panel.grid.minor = element_line(color = "grey90", size = 1.2),
    panel.grid.major = element_line(color = "grey90", size = 1.2),
    strip.text.y = element_text(size = 16, angle = 270, face="bold"), 
    strip.text.x = element_text(size = 18, face="bold"), 
    strip.background = element_rect(fill = "grey90", color = "black")
  )

# --- 6. Print plots in sequence ---
print(plot_Men)
print(plot_Women)