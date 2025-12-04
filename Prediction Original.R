################################################################################
# Script: Prediction.R
# Purpose:
#   - Fit a GLMM for male cicada counts (Männchen) using observed daily climate.
#   - Use this model to predict future daily mean cicada counts under RCP2.6, 4.5, 8.5
#     for the ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17 ensemble member.
#
# How to use:
#   1. Adjust the four data_dir_* paths below to point to your local folders.
#   2. Ensure all required R packages are installed.
#   3. Run the script in R / RStudio.
#
# This script was used in the following research paper "Dependence of the Abundance of Reed Glass-Winged Cicadas (Pentastiridius leporinus (Linnaeus, 1761))
# on Weather and Climate in the Upper Rhine Valley, Southwest Germany"
################################################################################

##########################################################################################
# Load the packages
##########################################################################################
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

##########################################################################################
# Define data directories (EDIT THESE WHEN RUNNING LOCALLY)
##########################################################################################

# Example project-relative layout (recommended for GitHub):
# data_dir_daily   <- "data/daily_climate"
# data_dir_cicada  <- "data/cicada"
# data_dir_RCP     <- "data/rcp"
# data_dir_output  <- "output"

data_dir_daily   <- "PATH/TO/DAILY_CLIMATE_DATA"
data_dir_cicada  <- "PATH/TO/CICADA_DATA"
data_dir_RCP     <- "PATH/TO/CLIMATEPROJECTION_DATA"
data_dir_output  <- "PATH/TO/OUTPUT_FOLDER"   # folder where Excel output will be saved

##########################################################################################
# Specify correct path and file name for cicada dataset
##########################################################################################

tasdaily <- read.csv(file.path(data_dir_daily,  "T_ERA5_daily_2020_2023.txt"))
prdaily  <- read.csv(file.path(data_dir_daily,  "P_HYRAS_daily_2020_2023.txt"))
cicada   <- read_excel(file.path(data_dir_cicada, "Completecicadadata.xlsx"))
names(tasdaily)
names(prdaily)
str(cicada)

#View(cicada)

# Convert Datum to Date type for temperature and precipitation
tasdaily$Datum <- as.Date(tasdaily$Datum)
prdaily$Datum  <- as.Date(prdaily$Datum)

climate_data <- merge(tasdaily, prdaily, by = c("Naturraum", "Datum"))

# Modify Naturraum names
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

# Create a new variable 'Klimaregion' by mapping Naturraum to Klimaregion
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

matched_data <- merge(cicada, climate_data, by = c("Datum","Naturraum","Klimaregion" ))

matched_data <- matched_data %>%
  mutate(Day = day(Datum))
names(matched_data)

# Standardise airtemp_mean and precipitation
matched_data <- matched_data %>%
  mutate(airtemp_mean_scaled = scale(tas),
         precipitation_scaled = scale(pr))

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

# Use the original data's mean and standard deviation to normalize the new data
airtemp_mean_mean  <- attr(matched_data$airtemp_mean_scaled, "scaled:center")
airtemp_mean_sd    <- attr(matched_data$airtemp_mean_scaled, "scaled:scale")
precipitation_mean <- attr(matched_data$precipitation_scaled, "scaled:center")
precipitation_sd   <- attr(matched_data$precipitation_scaled, "scaled:scale")

# Define a function to get the number of days in a month considering leap years
get_days_in_month <- function(year, month) {
  if (month == 2) {
    # February: check if it's a leap year
    if (leap_year(year)) {
      return(29)
    } else {
      return(28)
    }
  } else {
    # Other months
    return(days_in_month(as.Date(paste(year, month, 1, sep = "-"))))
  }
}

########################################################################################
####### RCP2.6
########################################################################################

temp   <- read.csv(file.path(data_dir_RCP,  "tas_rcp26_daily_2020-2100.txt"))
precip <- read.csv(file.path(data_dir_RCP,  "pr_rcp26_daily_2020-2100.txt"))
(unique(temp$GCMrunRCM))

# Filter tas dataset according to multimodel ensemble member
temp_data   <- temp[temp$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]
# Filter pr dataset
precip_data <- precip[precip$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]

# Convert Datum to Date type for temperature and precipitation
temp_data$Datum   <- as.Date(temp_data$Datum)
precip_data$Datum <- as.Date(precip_data$Datum)

# Aggregate temperature data to monthly averages
monthly_temp <- temp_data %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(tasAdjustInterp = mean(tasAdjustInterp, na.rm = TRUE))

# Aggregate precipitation data to monthly averages
monthly_precip <- precip_data %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(prAdjustInterp = sum(prAdjustInterp, na.rm = TRUE))

RCP26data <- merge(monthly_temp, monthly_precip, by = c("Naturraum", "Year","Month"))

# Modify Naturraum names
RCP26data$Naturraum <- gsub("Haardtrand", "Haardtrand", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Wetterau", "Wetterau", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Hardtebenen", "Hardtebenen", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Untermainebene", "Untermainebene", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Vortaunus", "Vortaunus", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Hessische Rheinebene", "Hessische_Rheinebene", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Rheingau", "Rheingau", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Ingelheimer Rheinebene", "Ingelheimer_Rheinebene", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("N.rdliche Oberrheinniederung", "Nördliche_Oberrheinniederung", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Neckar-Rhein-Ebene", "Neckar_Rhein_Ebene", RCP26data$Naturraum)
RCP26data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", RCP26data$Naturraum)

# Create a new variable 'Klimaregion' by mapping Naturraum to Klimaregion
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

RCP26data$Klimaregion <- klimaregion_mapping[RCP26data$Naturraum]

RCP26data$tasAdjustInterp <- RCP26data$tasAdjustInterp - 273

RCP26data_filtered <- RCP26data %>% filter(!is.na(Klimaregion))

# Initialize an empty data frame to accumulate predictions
all_predictions_df <- data.frame()

for (Klimaregionvalue in unique(RCP26data_filtered$Klimaregion)) {
  
  # Filter and prepare new data for prediction
  RCP26data_filt <- subset(RCP26data, Klimaregion == Klimaregionvalue)
  RCP26data_filt <- RCP26data_filt %>%
    mutate(Dayinterval = mapply(get_days_in_month, Year, Month))
  
  RCP26data_filt$tas <- RCP26data_filt$tasAdjustInterp
  RCP26data_filt$pr  <- RCP26data_filt$prAdjustInterp
  
  # Create new data for each Standort in the Klimaregion
  standortsandnaturraum <- unique(
    matched_data[matched_data$Klimaregion == Klimaregionvalue,
                 c("Standort", "Naturraum")]
  )
  if (nrow(standortsandnaturraum) == 0) {
    next
  }
  
  # Creating a new data frame and adding the Klimaregion column
  standortsandnaturraum_df <- data.frame(
    standortsandnaturraum,
    Klimaregion = Klimaregionvalue
  )
  
  RCP26data_filt <- merge(RCP26data_filt, standortsandnaturraum_df,
                          by = c("Klimaregion", "Naturraum"))
  
  # Normalize the predictors in the new data
  RCP26data_filt <- RCP26data_filt %>%
    mutate(airtemp_mean_scaled = (tas - airtemp_mean_mean) / airtemp_mean_sd,
           precipitation_scaled = (pr  - precipitation_mean) / precipitation_sd)
  
  # Predict future cicada counts using the normalized data
  predictions <- predict(model, newdata = RCP26data_filt, type = "response", se.fit = TRUE)
  
  # Transform predictions and standard errors back to the original scale
  exp_predictions <- predictions$fit
  exp_SE          <- predictions$se.fit
  
  # Create a data frame with predictions and their standard errors
  prediction_df <- data.frame(
    Year        = RCP26data_filt$Year,
    Month       = RCP26data_filt$Month,
    Standort    = RCP26data_filt$Standort,
    Naturraum   = RCP26data_filt$Naturraum,
    Klimaregion = RCP26data_filt$Klimaregion,
    Prediction  = exp_predictions,
    SE          = exp_SE
  )
  
  # Create a Date column for plotting
  prediction_df$Date <- as.Date(with(prediction_df, paste(Year, Month, 1, sep = "-")))
  
  # Append the current prediction_df to all_predictions_df
  all_predictions_df <- rbind(all_predictions_df, prediction_df)
}

########################################################################################
####### RCP4.5
########################################################################################

temp1   <- read.csv(file.path(data_dir_RCP,  "tas_rcp45_daily_2020-2100.txt"))
precip1 <- read.csv(file.path(data_dir_RCP,  "pr_rcp45_daily_2020-2100.txt"))

# Filter tas dataset
temp_data1   <- temp1[temp1$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]
# Filter pr dataset
precip_data1 <- precip1[precip1$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]

# Convert Datum to Date type for temperature and precipitation
temp_data1$Datum   <- as.Date(temp_data1$Datum)
precip_data1$Datum <- as.Date(precip_data1$Datum)

# Aggregate temperature data to monthly averages
monthly_temp1 <- temp_data1 %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(tasAdjustInterp = mean(tasAdjustInterp, na.rm = TRUE))

# Aggregate precipitation data to monthly averages
monthly_precip1 <- precip_data1 %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(prAdjustInterp = sum(prAdjustInterp, na.rm = TRUE))

RCP45data <- merge(monthly_temp1, monthly_precip1, by = c("Naturraum", "Year","Month"))

# Modify Naturraum names
RCP45data$Naturraum <- gsub("Haardtrand", "Haardtrand", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Wetterau", "Wetterau", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Hardtebenen", "Hardtebenen", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Untermainebene", "Untermainebene", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Vortaunus", "Vortaunus", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Hessische Rheinebene", "Hessische_Rheinebene", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Rheingau", "Rheingau", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Ingelheimer Rheinebene", "Ingelheimer_Rheinebene", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("N.rdliche Oberrheinniederung", "Nördliche_Oberrheinniederung", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Neckar-Rhein-Ebene", "Neckar_Rhein_Ebene", RCP45data$Naturraum)
RCP45data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", RCP45data$Naturraum)

# Create a new variable 'Klimaregion' by mapping Naturraum to Klimaregion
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

RCP45data$Klimaregion <- klimaregion_mapping[RCP45data$Naturraum]

RCP45data$tasAdjustInterp <- RCP45data$tasAdjustInterp - 273

RCP45data_filtered <- RCP45data %>% filter(!is.na(Klimaregion))

# Initialize an empty data frame to accumulate predictions
all_predictions_df1 <- data.frame()

for (Klimaregionvalue in unique(RCP45data_filtered$Klimaregion)) {
  
  # Filter and prepare new data for prediction
  RCP45data_filtered <- subset(RCP45data, Klimaregion == Klimaregionvalue)
  
  RCP45data_filtered <- RCP45data_filtered %>%
    mutate(Dayinterval = mapply(get_days_in_month, Year, Month))
  
  RCP45data_filtered$tas <- RCP45data_filtered$tasAdjustInterp
  RCP45data_filtered$pr  <- RCP45data_filtered$prAdjustInterp
  
  # Create new data for each Standort in the Klimaregion
  standortsandnaturraum <- unique(
    matched_data[matched_data$Klimaregion == Klimaregionvalue,
                 c("Standort", "Naturraum")]
  )
  if (nrow(standortsandnaturraum) == 0) {
    next
  }
  
  # Creating a new data frame and adding the Klimaregion column
  standortsandnaturraum_df <- data.frame(
    standortsandnaturraum,
    Klimaregion = Klimaregionvalue
  )
  
  RCP45data_filtered <- merge(RCP45data_filtered, standortsandnaturraum_df,
                              by = c("Klimaregion", "Naturraum"))
  
  # Normalize the predictors in the new data
  RCP45data_filtered <- RCP45data_filtered %>%
    mutate(airtemp_mean_scaled = (tas - airtemp_mean_mean) / airtemp_mean_sd,
           precipitation_scaled = (pr  - precipitation_mean) / precipitation_sd)
  
  # Predict future cicada counts using the normalized data
  predictions1 <- predict(model, newdata = RCP45data_filtered, type = "response", se.fit = TRUE)
  
  # Transform predictions and standard errors back to the original scale
  exp_predictions1 <- predictions1$fit
  exp_SE1          <- predictions1$se.fit
  
  # Create a data frame with predictions and their standard errors
  prediction_df1 <- data.frame(
    Year        = RCP45data_filtered$Year,
    Month       = RCP45data_filtered$Month,
    Standort    = RCP45data_filtered$Standort,
    Naturraum   = RCP45data_filtered$Naturraum,
    Klimaregion = RCP45data_filtered$Klimaregion,
    Prediction  = exp_predictions1,
    SE          = exp_SE1
  )
  
  # Create a Date column for plotting
  prediction_df1$Date <- as.Date(with(prediction_df1, paste(Year, Month, 1, sep = "-")))
  
  # Append the current prediction_df to all_predictions_df1
  all_predictions_df1 <- rbind(all_predictions_df1, prediction_df1)
}

########################################################################################
####### RCP8.5
########################################################################################

temp2   <- read.csv(file.path(data_dir_RCP,  "tas_rcp85_daily_2020-2100.txt"))
precip2 <- read.csv(file.path(data_dir_RCP,  "pr_rcp85_daily_2020-2100.txt"))

# Filter tas dataset
temp_data2   <- temp2[temp2$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]
# Filter pr dataset
precip_data2 <- precip2[precip2$GCMrunRCM == "ICHEC-EC-EARTH_r12i1p1_CLMcom-CCLM4-8-17", ]

# Convert Datum to Date type for temperature and precipitation
temp_data2$Datum   <- as.Date(temp_data2$Datum)
precip_data2$Datum <- as.Date(precip_data2$Datum)

# Aggregate temperature data to monthly averages
monthly_temp2 <- temp_data2 %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(tasAdjustInterp = mean(tasAdjustInterp, na.rm = TRUE))

# Aggregate precipitation data to monthly averages
monthly_precip2 <- precip_data2 %>%
  mutate(Year = as.numeric(format(Datum, "%Y")),
         Month = as.numeric(format(Datum, "%m"))) %>%
  group_by(Naturraum, Year, Month) %>%
  summarize(prAdjustInterp = sum(prAdjustInterp, na.rm = TRUE))

RCP85data <- merge(monthly_temp2, monthly_precip2, by = c("Naturraum", "Year","Month"))

# Modify Naturraum names
RCP85data$Naturraum <- gsub("Haardtrand", "Haardtrand", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Wetterau", "Wetterau", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Hardtebenen", "Hardtebenen", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Untermainebene", "Untermainebene", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Vortaunus", "Vortaunus", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Hessische Rheinebene", "Hessische_Rheinebene", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Rheingau", "Rheingau", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Ingelheimer Rheinebene", "Ingelheimer_Rheinebene", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("N.rdliche Oberrheinniederung", "Nördliche_Oberrheinniederung", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Neckar-Rhein-Ebene", "Neckar_Rhein_Ebene", RCP85data$Naturraum)
RCP85data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", RCP85data$Naturraum)

# Create a new variable 'Klimaregion' by mapping Naturraum to Klimaregion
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
RCP85data$Klimaregion <- klimaregion_mapping[RCP85data$Naturraum]

RCP85data$tasAdjustInterp <- RCP85data$tasAdjustInterp - 273

RCP85data_filtered <- RCP85data %>% filter(!is.na(Klimaregion))

# Initialize an empty data frame to accumulate predictions
all_predictions_df2 <- data.frame()

for (Klimaregionvalue in unique(RCP85data_filtered$Klimaregion)) {
  
  # Filter and prepare new data for prediction
  RCP85data_filtered <- subset(RCP85data, Klimaregion == Klimaregionvalue)
  
  # Add the 'days' column
  RCP85data_filtered <- RCP85data_filtered %>%
    mutate(Dayinterval = mapply(get_days_in_month, Year, Month))
  
  RCP85data_filtered$tas <- RCP85data_filtered$tasAdjustInterp
  RCP85data_filtered$pr  <- RCP85data_filtered$prAdjustInterp
  
  # Create new data for each Standort in the Klimaregion
  standortsandnaturraum <- unique(
    matched_data[matched_data$Klimaregion == Klimaregionvalue,
                 c("Standort", "Naturraum")]
  )
  if (nrow(standortsandnaturraum) == 0) {
    next
  }
  
  # Creating a new data frame and adding the Klimaregion column
  standortsandnaturraum_df <- data.frame(
    standortsandnaturraum,
    Klimaregion = Klimaregionvalue
  )
  
  RCP85data_filtered <- merge(RCP85data_filtered, standortsandnaturraum_df,
                              by = c("Klimaregion", "Naturraum"))
  
  # Normalize the predictors in the new data
  RCP85data_filtered <- RCP85data_filtered %>%
    mutate(airtemp_mean_scaled = (tas - airtemp_mean_mean) / airtemp_mean_sd,
           precipitation_scaled = (pr  - precipitation_mean) / precipitation_sd)
  
  # Predict future cicada counts using the normalized data
  predictions2 <- predict(model, newdata = RCP85data_filtered, type = "response", se.fit = TRUE)
  
  # Transform predictions and standard errors back to the original scale
  exp_predictions2 <- predictions2$fit
  exp_SE2          <- predictions2$se.fit
  
  # Create a data frame with predictions and their standard errors
  prediction_df2 <- data.frame(
    Year        = RCP85data_filtered$Year,
    Month       = RCP85data_filtered$Month,
    Standort    = RCP85data_filtered$Standort,
    Naturraum   = RCP85data_filtered$Naturraum,
    Klimaregion = RCP85data_filtered$Klimaregion,
    Prediction  = exp_predictions2,
    SE          = exp_SE2
  )
  
  # Create a Date column for plotting
  prediction_df2$Date <- as.Date(with(prediction_df2, paste(Year, Month, 1, sep = "-")))
  
  # Append the current prediction_df2 to all_predictions_df2
  all_predictions_df2 <- rbind(all_predictions_df2, prediction_df2)
}

# Define the new names for Klimaregion (used later in plots/tables if needed)
new_names <- c(
  "Alzeyer_HügellandundRheingau" = "Alzeyer Hügelland\n and Rheingau",
  "HaardtrandundVorderpfälzer_Tiefland" = "Haardtrand and \nVorderpfälzer Tiefland",
  "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene" = "Hardtebenen, Hessiche\n Rheinebene and Neckar-Rhein-Ebene",
  "Main_TaunusvorlandundUntermainebene" = "Main-Taunusvorland\n and Untermainebene",
  "Messeler_HügellandundVortaunusundRheinheimer_Hügelland" = "Messeler Hügelland, Vortaunus\n and Rheinheimer Hügelland",
  "Nördliche_Oberrheinniederung" = "Nördliche Oberrheinniederung",
  "Wetterau" = "Wetterau",
  "Ingelheimer_Rheinebene" = "Ingelheimer Rheinebene"
)

# Add a column to identify RCP scenario in each dataframe
all_predictions_df  <- all_predictions_df  %>% mutate(RCP = "RCP2.6")
all_predictions_df1 <- all_predictions_df1 %>% mutate(RCP = "RCP4.5")
all_predictions_df2 <- all_predictions_df2 %>% mutate(RCP = "RCP8.5")

# Combine all dataframes into one
combined_df <- bind_rows(all_predictions_df, all_predictions_df1, all_predictions_df2)

# Write the aggregated data frame to an Excel file
# Change the folder path and file names according to the ensemble used for the prediction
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
