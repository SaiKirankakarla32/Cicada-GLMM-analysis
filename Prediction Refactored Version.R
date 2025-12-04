################################################################################
# Script: Prediction Refactored version.R
# Purpose:
#   - Fit a GLMM for male cicada counts (Männchen) using observed daily climate.
#   - Use this model to predict future cicada counts under RCP2.6, 4.5, 8.5
#     for the ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17 ensemble member.
#
# How to use:
#   1. Adjust the four data_dir_* paths below to point to your local folders.
#   2. Ensure all required R packages are installed.
#   3. Run the script in R / RStudio.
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
# Define data directories (EDIT THESE WHEN RUNNING LOCALLY)
################################################################################

# Recommended project layout:
# data_dir_daily   <- "data/daily_climate"
# data_dir_cicada  <- "data/cicada"
# data_dir_RCP     <- "data/rcp"
# data_dir_output  <- "output"

data_dir_daily   <- "PATH/TO/DAILY_CLIMATE_DATA"
data_dir_cicada  <- "PATH/TO/CICADA_DATA"
data_dir_RCP     <- "PATH/TO/CLIMATEPROJECTION_DATA"
data_dir_output  <- "PATH/TO/OUTPUT_FOLDER"

################################################################################
# Load observed daily climate + cicada data
################################################################################

tasdaily <- read.csv(file.path(data_dir_daily,  "T_ERA5_daily_2020_2023.txt"))
prdaily  <- read.csv(file.path(data_dir_daily,  "P_HYRAS_daily_2020_2023.txt"))
cicada   <- read_excel(file.path(data_dir_cicada, "Completecicadadata.xlsx"))

names(tasdaily)
names(prdaily)
str(cicada)

tasdaily$Datum <- as.Date(tasdaily$Datum)
prdaily$Datum  <- as.Date(prdaily$Datum)

climate_data <- merge(tasdaily, prdaily, by = c("Naturraum", "Datum"))

# Harmonise Naturraum names
climate_data$Naturraum <- gsub("Haardtrand", "Haardtrand", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Wetterau", "Wetterau", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Hardtebenen", "Hardtebenen", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Untermainebene", "Untermainebene", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Vortaunus", "Vortaunus", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Hessische Rheinebene", "Hessische_Rheinebene", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Rheingau", "Rheingau", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Ingelheimer Rheinebene", "Ingelheimer_Rheinebene", climate_data$Naturraum)
climate_data$Naturraum <- gsub("N.rdliche Oberrheinniederung", "Nördliche_Oberrheinniederung", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Neckar-Rhein-Ebene", "Neckar_Rhein_Ebene", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", climate_data$Naturraum)

# Map Naturraum → Klimaregion (used for observed data AND RCP)
klimaregion_mapping <- c(
  "Alzeyer_Hügelland" = "Alzeyer_HügellandundRheingau",
  "Rheingau" = "Alzeyer_HügellandundRheingau",
  "Haardtrand" = "HaardtrandundVorderpfälzer_Tiefland",
  "Vorderpfälzer_Tiefland" = "HaardtrandundVorderpfälzer_Tiefland",
  "Hardtebenen" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Hessische_Rheinebene" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Vortaunus" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Ingelheimer_Rheinebene" = "Ingelheimer_Rheinebene",
  "Main_Taunusvorland" = "Main_TaunusvorlandundUntermainebene",
  "Untermainebene" = "Main_TaunusvorlandundUntermainebene",
  "Messeler_Hügelland" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Neckar_Rhein_Ebene" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Rheinheimer_Hügelland" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Nördliche_Oberrheinniederung" = "Nördliche_Oberrheinniederung",
  "Wetterau" = "Wetterau"
)

climate_data$Klimaregion <- klimaregion_mapping[climate_data$Naturraum]

matched_data <- merge(cicada, climate_data,
                      by = c("Datum","Naturraum","Klimaregion"))

matched_data <- matched_data %>%
  mutate(Day = day(Datum))

# Standardise daily predictors (tas, pr)
matched_data <- matched_data %>%
  mutate(
    airtemp_mean_scaled   = scale(tas),
    precipitation_scaled  = scale(pr)
  )

# Fit GLMM on observed data ## For females change to Weibchen
model <- glmmTMB(
  Männchen ~ airtemp_mean_scaled + I(airtemp_mean_scaled^2) +
    precipitation_scaled + I(precipitation_scaled^2) +
    (1 | Klimaregion:Year:Month) + (1 | Klimaregion:Standort) +
    offset(log(Dayinterval)),
  family    = nbinom2,
  data      = matched_data,
  ziformula = ~0
)

summary(model)

# Store scaling parameters for later use with RCP data
airtemp_mean_mean  <- attr(matched_data$airtemp_mean_scaled, "scaled:center")
airtemp_mean_sd    <- attr(matched_data$airtemp_mean_scaled, "scaled:scale")
precipitation_mean <- attr(matched_data$precipitation_scaled, "scaled:center")
precipitation_sd   <- attr(matched_data$precipitation_scaled, "scaled:scale")

################################################################################
# Helper: days in month, used to construct Dayinterval for monthly predictions
################################################################################

get_days_in_month <- function(year, month) {
  if (month == 2) {
    if (leap_year(year)) 29 else 28
  } else {
    days_in_month(as.Date(paste(year, month, 1, sep = "-")))
  }
}

################################################################################
# Helper: build predictions for a given RCP scenario (2.6 / 4.5 / 8.5)
################################################################################
# This function encapsulates the repeated logic you originally wrote for RCP2.6,
# RCP4.5 and RCP8.5, just parameterised by file names and scenario label.
################################################################################

predict_for_rcp <- function(temp_file, precip_file, rcp_label) {
  
  # Read ensemble member for given scenario
  temp   <- read.csv(file.path(data_dir_RCP, temp_file))
  precip <- read.csv(file.path(data_dir_RCP, precip_file))
  
  # Filter for ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17 # You can filter for your specific climate ensemble member
  temp_data   <- temp[temp$GCMrunRCM   == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]
  precip_data <- precip[precip$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]
  
  # Dates
  temp_data$Datum   <- as.Date(temp_data$Datum)
  precip_data$Datum <- as.Date(precip_data$Datum)
  
  # Aggregate to monthly mean (tas) and monthly sum (pr)
  monthly_temp <- temp_data %>%
    mutate(
      Year  = as.numeric(format(Datum, "%Y")),
      Month = as.numeric(format(Datum, "%m"))
    ) %>%
    group_by(Naturraum, Year, Month) %>%
    summarize(tasAdjustInterp = mean(tasAdjustInterp, na.rm = TRUE),
              .groups = "drop")
  
  monthly_precip <- precip_data %>%
    mutate(
      Year  = as.numeric(format(Datum, "%Y")),
      Month = as.numeric(format(Datum, "%m"))
    ) %>%
    group_by(Naturraum, Year, Month) %>%
    summarize(prAdjustInterp = sum(prAdjustInterp, na.rm = TRUE),
              .groups = "drop")
  
  rcp_data <- merge(monthly_temp, monthly_precip,
                    by = c("Naturraum", "Year", "Month"))
  
  # Harmonise Naturraum names in RCP data (same rules as observed)
  rcp_data$Naturraum <- gsub("Haardtrand", "Haardtrand", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Wetterau", "Wetterau", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Hardtebenen", "Hardtebenen", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Untermainebene", "Untermainebene", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Vortaunus", "Vortaunus", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Hessische Rheinebene", "Hessische_Rheinebene", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Rheingau", "Rheingau", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Ingelheimer Rheinebene", "Ingelheimer_Rheinebene", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("N.rdliche Oberrheinniederung", "Nördliche_Oberrheinniederung", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Neckar-Rhein-Ebene", "Neckar_Rhein_Ebene", rcp_data$Naturraum)
  rcp_data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", rcp_data$Naturraum)
  
  # Map Klimaregion
  rcp_data$Klimaregion <- klimaregion_mapping[rcp_data$Naturraum]
  rcp_data$tasAdjustInterp <- rcp_data$tasAdjustInterp - 273  # K → °C
  
  rcp_data_filtered <- rcp_data %>%
    filter(!is.na(Klimaregion))
  
  # Container for all predictions for this scenario
  all_predictions <- data.frame()
  
  for (Klimaregionvalue in unique(rcp_data_filtered$Klimaregion)) {
    
    # Subset this climate region
    rcp_region <- subset(rcp_data, Klimaregion == Klimaregionvalue)
    
    # Add Dayinterval (days in each month)
    rcp_region <- rcp_region %>%
      mutate(Dayinterval = mapply(get_days_in_month, Year, Month))
    
    # Rename tas/pr for compatibility with matched_data/model
    rcp_region$tas <- rcp_region$tasAdjustInterp
    rcp_region$pr  <- rcp_region$prAdjustInterp
    
    # All standorts in this Klimaregion from observed data
    standortsandnaturraum <- unique(
      matched_data[matched_data$Klimaregion == Klimaregionvalue,
                   c("Standort", "Naturraum")]
    )
    if (nrow(standortsandnaturraum) == 0) {
      next
    }
    
    # Create full grid: monthly climate × Standort within region
    standortsandnaturraum_df <- data.frame(
      standortsandnaturraum,
      Klimaregion = Klimaregionvalue
    )
    
    rcp_region <- merge(rcp_region, standortsandnaturraum_df,
                        by = c("Klimaregion", "Naturraum"))
    
    # Scale predictors using observed-data mean & sd
    rcp_region <- rcp_region %>%
      mutate(
        airtemp_mean_scaled = (tas - airtemp_mean_mean)  / airtemp_mean_sd,
        precipitation_scaled = (pr  - precipitation_mean) / precipitation_sd
      )
    
    # Predict future cicada counts
    preds <- predict(model, newdata = rcp_region,
                     type = "response", se.fit = TRUE)
    
    # Wrap into a data frame
    pred_df <- data.frame(
      Year        = rcp_region$Year,
      Month       = rcp_region$Month,
      Standort    = rcp_region$Standort,
      Naturraum   = rcp_region$Naturraum,
      Klimaregion = rcp_region$Klimaregion,
      Prediction  = preds$fit,
      SE          = preds$se.fit
    )
    
    pred_df$Date <- as.Date(with(pred_df, paste(Year, Month, 1, sep = "-")))
    
    all_predictions <- rbind(all_predictions, pred_df)
  }
  
  # Tag with scenario label
  all_predictions$RCP <- rcp_label
  
  return(all_predictions)
}

################################################################################
# Run predictions for all RCP scenarios using the helper function
################################################################################

rcp_configs <- list(
  list(label = "RCP2.6",
       temp_file   = "tas_rcp26_daily_2020-2100.txt",
       precip_file = "pr_rcp26_daily_2020-2100.txt"),
  list(label = "RCP4.5",
       temp_file   = "tas_rcp45_daily_2020-2100.txt",
       precip_file = "pr_rcp45_daily_2020-2100.txt"),
  list(label = "RCP8.5",
       temp_file   = "tas_rcp85_daily_2020-2100.txt",
       precip_file = "pr_rcp85_daily_2020-2100.txt")
)

prediction_list <- lapply(
  rcp_configs,
  function(cfg) {
    predict_for_rcp(
      temp_file   = cfg$temp_file,
      precip_file = cfg$precip_file,
      rcp_label   = cfg$label
    )
  }
)

combined_df <- bind_rows(prediction_list)

################################################################################
# (Optional) Correct the names for Klimaregion where used in plots/tables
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
# Save results
################################################################################

output_subdir <- file.path(
  data_dir_output,
  "PredictionICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17"
)

if (!dir.exists(output_subdir)) {
  dir.create(output_subdir, recursive = TRUE)
}

write_xlsx(
  combined_df,
  file.path(output_subdir,
            "MaleICHEC_EC_EARTH_r12i1p1_CLMcom_CCLM4_8_17.xlsx")
)

########################
