################################################################################
# Script: Prediction plots.R
#
# Purpose:
#   - Read predicted male and female cicada counts from multiple GCM–RCM
#     combinations and RCP scenarios.
#   - Aggregate predictions by year, climate region, and RCP.
#   - Plot:
#       (1) Regional prediction trajectories with 95% CIs by RCP
#       (2) Study-area level adjusted predicted counts (male & female) over time
#
# Usage:
#   1. Adjust 'prediction_dir' and (optionally) the subfolder structure below.
#   2. Make sure the prediction Excel files exist (output from prediction scripts).
#   3. Ensure 'daily_data' (with Männchen, Weibchen, Dayinterval, Klimaregion)
#      is available in your environment if you run the scaling/adjusted section.
################################################################################

################################################################################
# Load packages
################################################################################
library(readxl)
library(writexl)
library(openxlsx)
library(MuMIn)
library(lme4)
library(ggplot2)
library(sjPlot)
library(emmeans)
library(dplyr)
library(e1071)
library(MASS)
library(nnet)
library(glmnet)
library(caret)
library(gridExtra)
library(cowplot)
library(stringr)
library(glmmTMB)
library(forecast)
library(prophet)
library(car)
library(performance)
library(DHARMa)
library(lubridate)
library(tidyr)
library(zoo)
library(grid)
library(sf)
library(ggspatial)

################################################################################
# Define base directory for prediction outputs (EDIT THIS FOR YOUR SYSTEM)
################################################################################

# Recommended project layout example:
# prediction_dir <- "output/Predictionoutput"

prediction_dir <- "PATH/TO/PREDICTION_OUTPUT"

################################################################################
# Specify the correct path to male and female cicada predictions which are obtained from Prediction Original.R
################################################################################

file_paths_male <- list(
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17",
    "MaleICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_KNMI_RACMO22E",
    "MaleICHEC_EC_EARTH_r12i1p1_KNMI_RACMO22E.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_SMHI_RCA4",
    "MaleICHEC_EC_EARTH_r12i1p1_SMHI_RCA4.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMIROC_MIROC5_r1i1p1_CLMcom_CCLM4_8_17",
    "MaleMIROC_MIROC5_r1i1p1_CLMcom_CCLM4_8_17.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMPI_M_MPI_ESM_LR_r1i1p1_UHOH_WRF361H",
    "MaleMPI_M_MPI_ESM_LR_r1i1p1_UHOH_WRF361H.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMPI_M_MPI_ESM_LR_SMHI_RCA4",
    "MaleMPI_M_MPI_ESM_LR_SMHI_RCA4.xlsx"
  )
)

file_paths_female <- list(
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17",
    "FemaleICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_KNMI_RACMO22E",
    "FemaleICHEC_EC_EARTH_r12i1p1_KNMI_RACMO22E.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionICHEC_EC_EARTH_r12i1p1_SMHI_RCA4",
    "FemaleICHEC_EC_EARTH_r12i1p1_SMHI_RCA4.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMIROC_MIROC5_r1i1p1_CLMcom_CCLM4_8_17",
    "FemaleMIROC_MIROC5_r1i1p1_CLMcom_CCLM4_8_17.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMPI_M_MPI_ESM_LR_r1i1p1_UHOH_WRF361H",
    "FemaleMPI_M_MPI_ESM_LR_r1i1p1_UHOH_WRF361H.xlsx"
  ),
  file.path(
    prediction_dir,
    "PredictionMPI_M_MPI_ESM_LR_SMHI_RCA4",
    "FemaleMPI_M_MPI_ESM_LR_SMHI_RCA4.xlsx"
  )
)

################################################################################
# Helper: read Excel and add GCM–RCM combination column
################################################################################

read_and_add_gcmrcm <- function(file_path) {
  df <- read_excel(file_path)
  
  # Extract GCM-RCM combination from the file name
  # e.g. "MaleICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17.xlsx" ->
  #      "ICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17"
  gcm_rcm <- gsub(".*(Male|Female)(.*)\\.xlsx$", "\\2", basename(file_path))
  
  df <- df %>%
    mutate(GCM_RCM = gcm_rcm)
  
  return(df)
}

################################################################################
# Read and combine male & female prediction files
################################################################################

male_data_list    <- lapply(file_paths_male,   read_and_add_gcmrcm)
combined_male_df  <- bind_rows(male_data_list)

female_data_list  <- lapply(file_paths_female, read_and_add_gcmrcm)
combined_female_df <- bind_rows(female_data_list)

################################################################################
# Define display names for Klimaregion
################################################################################

new_names <- c(
  "Alzeyer_HügellandundRheingau" =
    "Alzeyer Hügelland\n and Rheingau",
  "HaardtrandundVorderpfälzer_Tiefland" =
    "Haardtrand and \nVorderpfälzer Tiefland",
  "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene" =
    "Hardtebenen, Hessiche\n Rheinebene and Neckar-Rhein-Ebene",
  "Main_TaunusvorlandundUntermainebene" =
    "Main-Taunusvorland\n and Untermainebene",
  "Messeler_HügellandundVortaunusundRheinheimer_Hügelland" =
    "Messeler Hügelland, Vortaunus\n and Rheinheimer Hügelland",
  "Nördliche_Oberrheinniederung" =
    "Nördliche Oberrheinniederung",
  "Wetterau" =
    "Wetterau",
  "Ingelheimer_Rheinebene" =
    "Ingelheimer Rheinebene"
)

################################################################################
# Growing-season summaries and 95% CI for male predictions
################################################################################

# Filter the growing season (April–October) for males
combined_male_df <- combined_male_df %>%
  filter(Month >= 4 & Month <= 10)

# Summarise by Year, Klimaregion, RCP
combined_male_df1 <- combined_male_df %>%
  group_by(Year, Klimaregion, RCP) %>%
  summarise(
    Prediction = mean(Prediction, na.rm = TRUE),
    se         = mean(SE, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(
    Lower_CI = pmax(0, Prediction - 1.96 * se),
    Upper_CI = Prediction + 1.96 * se
  )

# Define unique climate regions for plotting
unique_klimaregions <- sort(unique(combined_male_df1$Klimaregion))

################################################################################
# Base R prediction plots with CIs by Klimaregion and RCP (Male)
################################################################################

# 4x2 grid (adjusts automatically to number of Klimaregion values)
par(
  mfrow = c(ceiling(length(unique_klimaregions) / 2), 2),
  mar   = c(4, 6, 2.6, 1),
  mgp   = c(2, 0.7, 0)
)

for (klimaregion in unique_klimaregions) {
  klimaregion_data <- subset(combined_male_df1, Klimaregion == klimaregion)
  klimaregion_name <- new_names[klimaregion]
  
  title_text <- paste(strwrap(klimaregion_name, width = 50), collapse = "\n")
  
  plot(
    klimaregion_data$Year, klimaregion_data$Lower_CI, type = "n",
    xlab = "Year",
    ylab = "Male abundance\n (Count per day)",
    main = title_text,
    ylim = range(c(klimaregion_data$Lower_CI,
                   klimaregion_data$Upper_CI), na.rm = TRUE),
    cex.lab  = 1.6,
    cex.main = 1.7,
    cex.axis = 1.6
  )
  
  # Add CI band + mean line for each RCP
  for (rcp in unique(klimaregion_data$RCP)) {
    rcp_data <- subset(klimaregion_data, RCP == rcp)
    
    # Choose colours by scenario
    ci_col <- ifelse(
      rcp == "RCP2.6", "#33cc33",
      ifelse(rcp == "RCP4.5", "#3399FF", "#cc3333")
    )
    line_col <- ifelse(
      rcp == "RCP2.6", "darkgreen",
      ifelse(rcp == "RCP4.5", "blue", "darkred")
    )
    
    polygon(
      c(rcp_data$Year, rev(rcp_data$Year)),
      c(rcp_data$Lower_CI, rev(rcp_data$Upper_CI)),
      col    = adjustcolor(ci_col, alpha.f = 0.3),
      border = NA
    )
    
    lines(rcp_data$Year, rcp_data$Prediction,
          col = line_col, lwd = 2)
  }
}

# Legend
plot.new()
legend(
  "left",
  legend = c(
    "RCP2.6 (95% Confidence Interval)",
    "RCP4.5 (95% Confidence Interval)",
    "RCP8.5 (95% Confidence Interval)"
  ),
  col     = c("darkgreen", "blue", "darkred"),
  lty     = 1,
  lwd     = 4,
  seg.len = 5,
  x.intersp = 2,
  cex     = 2,
  bty     = "n"
)

# Reset layout
par(mfrow = c(1, 1))

################################################################################
# Projected daily maximum male/female cicada counts based on 2020–2023
# (Requires 'daily_data' from your modeling workflow)
################################################################################

# 'daily_data' should contain at least:
#   Klimaregion, Männchen, Weibchen, Dayinterval
# This is typically created in your prediction scripts.

scaling_factors <- daily_data %>%
  mutate(
    Männchen_Adjusted = Männchen / Dayinterval,
    Weibchen_Adjusted = Weibchen / Dayinterval
  ) %>%
  group_by(Klimaregion) %>%
  summarise(
    Mean_Männchen           = mean(Männchen_Adjusted, na.rm = TRUE),
    MaxMännchen_95th_Quantile = quantile(Männchen_Adjusted, probs = 0.95,
                                         na.rm = TRUE),
    Mean_Weibchen           = mean(Weibchen_Adjusted, na.rm = TRUE),
    MaxWeibchen_95th_Quantile = quantile(Weibchen_Adjusted, probs = 0.95,
                                         na.rm = TRUE),
    .groups = "drop"
  ) %>%
  summarise(
    Klimaregion = Klimaregion,
    Scaling_FactorMännchen =
      min(MaxMännchen_95th_Quantile, na.rm = TRUE) / Mean_Männchen,
    Scaling_FactorWeibchen =
      min(MaxWeibchen_95th_Quantile, na.rm = TRUE) / Mean_Weibchen
  )

################################################################################
# Study-area adjusted predictions for females
################################################################################

combined_female_df1 <- combined_female_df %>%
  group_by(Year, Klimaregion, RCP) %>%
  summarise(
    Prediction = mean(Prediction, na.rm = TRUE),
    se         = mean(SE, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  left_join(scaling_factors, by = "Klimaregion") %>%
  mutate(
    Observed_Estimate = Prediction * Scaling_FactorWeibchen,
    Klimaregion = case_when(
      Klimaregion == "Alzeyer_HügellandundRheingau" ~
        "Alzeyer Hügelland and Rheingau",
      Klimaregion == "HaardtrandundVorderpfälzer_Tiefland" ~
        "Haardtrand and Vorderpfälzer Tiefland",
      Klimaregion == "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene" ~
        "Hardtebenen, Hessiche Rheinebene and Neckar-Rhein-Ebene",
      Klimaregion == "Main_TaunusvorlandundUntermainebene" ~
        "Main-Taunusvorland and Untermainebene",
      Klimaregion == "Messeler_HügellandundVortaunusundRheinheimer_Hügelland" ~
        "Messeler Hügelland, Vortaunus and Rheinheimer Hügelland",
      Klimaregion == "Nördliche_Oberrheinniederung" ~
        "Nördliche Oberrheinniederung",
      Klimaregion == "Wetterau" ~
        "Wetterau",
      Klimaregion == "Ingelheimer_Rheinebene" ~
        "Ingelheimer Rheinebene",
      TRUE ~ Klimaregion
    )
  )

################################################################################
# Study-area adjusted predictions for males
################################################################################

combined_male_df1 <- combined_male_df %>%
  group_by(Year, Klimaregion, RCP) %>%
  summarise(
    Prediction = mean(Prediction, na.rm = TRUE),
    se         = mean(SE, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  left_join(scaling_factors, by = "Klimaregion") %>%
  mutate(
    Observed_Estimate = Prediction * Scaling_FactorMännchen,
    Klimaregion = case_when(
      Klimaregion == "Alzeyer_HügellandundRheingau" ~
        "Alzeyer Hügelland and Rheingau",
      Klimaregion == "HaardtrandundVorderpfälzer_Tiefland" ~
        "Haardtrand and Vorderpfälzer Tiefland",
      Klimaregion == "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene" ~
        "Hardtebenen, Hessiche Rheinebene and Neckar-Rhein-Ebene",
      Klimaregion == "Main_TaunusvorlandundUntermainebene" ~
        "Main-Taunusvorland and Untermainebene",
      Klimaregion == "Messeler_HügellandundVortaunusundRheinheimer_Hügelland" ~
        "Messeler Hügelland, Vortaunus and Rheinheimer Hügelland",
      Klimaregion == "Nördliche_Oberrheinniederung" ~
        "Nördliche Oberrheinniederung",
      Klimaregion == "Wetterau" ~
        "Wetterau",
      Klimaregion == "Ingelheimer_Rheinebene" ~
        "Ingelheimer Rheinebene",
      TRUE ~ Klimaregion
    )
  )

################################################################################
# Aggregate to whole-study-area time series
################################################################################

study_area_df <- combined_male_df1 %>%
  group_by(Year, RCP) %>%
  summarise(
    Observed_Estimate = sum(Observed_Estimate, na.rm = TRUE),
    .groups = "drop"
  )

study_area_df1 <- combined_female_df1 %>%
  group_by(Year, RCP) %>%
  summarise(
    Observed_Estimate = sum(Observed_Estimate, na.rm = TRUE),
    .groups = "drop"
  )

################################################################################
# ggplot: study-area adjusted male & female counts over time
################################################################################

plot_male <- ggplot(study_area_df,
                    aes(x = Year, y = Observed_Estimate)) +
  geom_line(aes(color = RCP, group = RCP),
            size = 0.5, alpha = 0.8) +
  labs(
    x = "Year",
    y = "Adjusted predicted male\ncicada count per day"
  ) +
  theme_minimal() +
  theme(
    plot.title   = element_text(size = 8, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x  = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 8),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text  = element_text(size = 7),
    legend.position   = "bottom",
    legend.key.size   = unit(0.8, "cm"),
    legend.margin     = margin(t = -10, r = 18, b = 5, l = -5, unit = "pt"),
    panel.grid.major  =
      element_line(size = 0.3, linetype = "dashed", color = "gray")
  ) +
  scale_color_manual(
    values = c(
      "RCP2.6" = "green",
      "RCP4.5" = "blue",
      "RCP8.5" = "red"
    ),
    name = "Scenario"
  )

plot_female <- ggplot(study_area_df1,
                      aes(x = Year, y = Observed_Estimate)) +
  geom_line(aes(color = RCP, group = RCP),
            size = 0.5, alpha = 0.8) +
  labs(
    x = "Year",
    y = "Adjusted predicted female\ncicada count per day"
  ) +
  theme_minimal() +
  theme(
    plot.title   = element_text(size = 8, hjust = 0.5),
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x  = element_text(size = 8, angle = 45, hjust = 1),
    axis.text.y  = element_text(size = 8),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text  = element_text(size = 7),
    legend.position   = "bottom",
    legend.key.size   = unit(0.8, "cm"),
    legend.margin     = margin(t = -10, r = 18, b = 5, l = -5, unit = "pt"),
    panel.grid.major  =
      element_line(size = 0.3, linetype = "dashed", color = "gray")
  ) +
  scale_color_manual(
    values = c(
      "RCP2.6" = "green",
      "RCP4.5" = "blue",
      "RCP8.5" = "red"
    ),
    name = "Scenario"
  )

final <- grid.arrange(plot_male, plot_female, ncol = 2)
