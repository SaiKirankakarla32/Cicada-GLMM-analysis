################################################################################
# Script: quadratic_plots.R
# Purpose: Fit GLMMs of cicada counts vs temperature & precipitation and
#          produce quadratic response curves for daily and long-term climate.
# Author: Sai Kiran Kakarla
#
# Inputs (relative paths):
#   data/daily_climate/T_ERA5_daily_2020_2023.txt
#   data/daily_climate/P_HYRAS_daily_2020_2023.txt
#   data/cicada/Completecicadadata.xlsx
#
# Output:
#   - Combined plot stored in object: finalpl
################################################################################

# Load required packages -----------------------------------------------------
library(readxl)
library(glmmTMB)
library(emmeans)
library(MuMIn)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(lubridate)
library(tidyr)
library(zoo)

# Data directories (EDIT when running locally) -------------------------------
daily_climate_dir <- "data/daily_climate"
cicada_dir        <- "data/cicada"

# Import datasets ------------------------------------------------------------
tasdaily <- read.csv(file.path(daily_climate_dir, "T_ERA5_daily_2020_2023.txt"))
prdaily  <- read.csv(file.path(daily_climate_dir, "P_HYRAS_daily_2020_2023.txt"))
cicada   <- read_excel(file.path(cicada_dir, "Completecicadadata.xlsx"))

names(tasdaily)
names(prdaily)
names(cicada)

unique(cicada$Standort)

# Convert Datum fields
tasdaily$Datum <- as.Date(tasdaily$Datum)
prdaily$Datum  <- as.Date(prdaily$Datum)

# Merge climate data
climate_data <- merge(tasdaily, prdaily, by = c("Naturraum", "Datum"))

# Standardize Naturraum names ------------------------------------------------
climate_data$Naturraum <- gsub("Alzeyer H.gelland", "Alzeyer_Hügelland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Vorderpf.lzer Tiefland", "Vorderpfälzer_Tiefland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Main-Taunusvorland", "Main_Taunusvorland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Messeler H.gelland", "Messeler_Hügelland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Rheinheimer H.gelland", "Rheinheimer_Hügelland", climate_data$Naturraum)
climate_data$Naturraum <- gsub("N.rdliche Oberrheinniederung",
                               "Nördliche_Oberrheinniederung", climate_data$Naturraum)
climate_data$Naturraum <- gsub("Neckar-Rhein-Ebene",
                               "Neckar_Rhein_Ebene", climate_data$Naturraum)

# Map Naturraum → Klimaregion ------------------------------------------------
klimaregion_mapping <- c(
  "Alzeyer_Hügelland" = "Alzeyer_HügellandundRheingau",
  "Rheingau" = "Alzeyer_HügellandundRheingau",
  "Haardtrand" = "HaardtrandundVorderpfälzer_Tiefland",
  "Vorderpfälzer_Tiefland" = "HaardtrandundVorderpfälzer_Tiefland",
  "Hardtebenen" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Hessische_Rheinebene" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Vortaunus" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Messeler_Hügelland" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Rheinheimer_Hügelland" = "Messeler_HügellandundVortaunusundRheinheimer_Hügelland",
  "Main_Taunusvorland" = "Main_TaunusvorlandundUntermainebene",
  "Untermainebene" = "Main_TaunusvorlandundUntermainebene",
  "Neckar_Rhein_Ebene" = "HardtebenenundHessiche_RheinebeneundNeckar_Rhein_Ebene",
  "Ingelheimer_Rheinebene" = "Ingelheimer_Rheinebene",
  "Wetterau" = "Wetterau",
  "Nördliche_Oberrheinniederung" = "Nördliche_Oberrheinniederung"
)

climate_data$Klimaregion <- klimaregion_mapping[climate_data$Naturraum]

# Merge cicada + climate -----------------------------------------------------
matched_data <- merge(cicada, climate_data,
                      by = c("Datum", "Naturraum", "Klimaregion"))

# Create scaled datasets -----------------------------------------------------
daily_data <- matched_data %>%
  mutate(airtemp_mean_scaled = scale(tas),
         precipitation_scaled = scale(pr))

long_term_climate <- matched_data %>%
  mutate(airtemp_mean_scaled = scale(MEAN_temp),
         precipitation_scaled = scale(MEAN_Niederschlag))

# Fit GLMM models ------------------------------------------------------------
model <- glmmTMB(
  Männchen ~ airtemp_mean_scaled + I(airtemp_mean_scaled^2) +
    precipitation_scaled + I(precipitation_scaled^2) +
    (1 | Klimaregion:Year:Month) + (1 | Klimaregion:Standort) +
    offset(log(Dayinterval)),
  family = nbinom2,
  data = daily_data,
  ziformula = ~0
)

model1 <- glmmTMB(
  Männchen ~ airtemp_mean_scaled + I(airtemp_mean_scaled^2) +
    precipitation_scaled + I(precipitation_scaled^2) +
    (1 | Klimaregion:Year:Month) + (1 | Klimaregion:Standort) +
    offset(log(Dayinterval)),
  family = nbinom2,
  data = long_term_climate,
  ziformula = ~0
)
summary(model1)
r.squaredGLMM(model1)

# Generate predictions for air temperature for daily data model
temp_emmeans <- emmeans(
  model, 
  ~ airtemp_mean_scaled, type="response",
  at = list(airtemp_mean_scaled = seq(
    min(daily_data$airtemp_mean_scaled), 
    max(daily_data$airtemp_mean_scaled), 
    length.out = 100
  ))
)

# Generate predictions for air temperature for long-term data model
temp_emmeans1 <- emmeans(
  model1, 
  ~ airtemp_mean_scaled, type="response",
  at = list(airtemp_mean_scaled = seq(
    min(long_term_climate$airtemp_mean_scaled), 
    max(long_term_climate$airtemp_mean_scaled), 
    length.out = 100
  ))
)

# Back-transform scaled temperature to original units for daily temperatures
temp_pred <- as.data.frame(temp_emmeans) %>%
  mutate(
    Temperature = airtemp_mean_scaled * attr(daily_data$airtemp_mean_scaled, "scaled:scale") +
      attr(daily_data$airtemp_mean_scaled, "scaled:center")
  )

# Back-transform scaled temperature to original units for long-term precipitation
temp_pred1 <- as.data.frame(temp_emmeans1) %>%
  mutate(
    Temperature = airtemp_mean_scaled * attr(long_term_climate$airtemp_mean_scaled, "scaled:scale") +
      attr(long_term_climate$airtemp_mean_scaled, "scaled:center")
  )

# Generate predictions for precipitation for daily data model
precip_emmeans <- emmeans(
  model, 
  ~ precipitation_scaled, type="response",
  at = list(precipitation_scaled = seq(
    min(daily_data$precipitation_scaled), 
    max(daily_data$precipitation_scaled), 
    length.out = 100
  ))
)

# Generate predictions for precipitation for long-term data model
precip_emmeans1 <- emmeans(
  model1, 
  ~ precipitation_scaled, type="response",
  at = list(precipitation_scaled = seq(
    min(long_term_climate$precipitation_scaled), 
    max(long_term_climate$precipitation_scaled), 
    length.out = 100
  ))
)

# Back-transform scaled precipitation to original units for daily precipitation
precip_pred <- as.data.frame(precip_emmeans) %>%
  mutate(
    Precipitation = precipitation_scaled * attr(daily_data$precipitation_scaled, "scaled:scale") +
      attr(daily_data$precipitation_scaled, "scaled:center")
  )

# Back-transform scaled precipitation to original units for long-term precipitation
precip_pred1 <- as.data.frame(precip_emmeans1) %>%
  mutate(
    Precipitation = precipitation_scaled * attr(long_term_climate$precipitation_scaled, "scaled:scale") +
      attr(long_term_climate$precipitation_scaled, "scaled:center")
  )

# Group observed data (Daily and Long-Term)
temp_observed_daily <- daily_data %>%
  mutate(Männchen_Adjusted = Weibchen / Dayinterval) %>%
  group_by(tas) %>%
  summarise(Männchen_Count = mean(Männchen_Adjusted, na.rm = TRUE)) %>%
  rename(Temperature = tas)

precip_observed_daily <- daily_data %>%
  mutate(Männchen_Adjusted = Weibchen / Dayinterval) %>%
  group_by(pr) %>%
  summarise(Männchen_Count = mean(Männchen_Adjusted, na.rm = TRUE)) %>%
  rename(Precipitation = pr)

temp_observed_long <- long_term_climate %>%
  mutate(Männchen_Adjusted = Weibchen / Dayinterval) %>%
  group_by(MEAN_temp) %>%
  summarise(Männchen_Count = mean(Männchen_Adjusted, na.rm = TRUE)) %>%
  rename(Temperature = MEAN_temp)

precip_observed_long <- long_term_climate %>%
  mutate(Männchen_Adjusted = Weibchen / Dayinterval) %>%
  group_by(MEAN_Niederschlag) %>%
  summarise(Männchen_Count = mean(Männchen_Adjusted, na.rm = TRUE)) %>%
  rename(Precipitation = MEAN_Niederschlag)

# Construct quadratic equations as text for daily data
temp_eq_daily <- paste0("y = exp(", round(coef[1], 2), " + ", round(coef[3], 2), "x + ", round(coef[2], 2), "x^2)")
precip_eq_daily <- paste0("y = exp(", round(coef[1], 2), " + ", round(coef[5], 2), "x + ", round(coef[4], 2), "x^2)")

# Construct quadratic equations as text for long-term data
temp_eq_long_term <- paste0("y = exp(", round(coef1[1], 2), " + ", round(coef1[3], 2), "x + ", round(coef1[2], 2), "x^2)")
precip_eq_long_term <- paste0("y = exp(", round(coef1[1], 2), " + ", round(coef1[5], 2), "x + ", round(coef1[4], 2), "x^2)")

### Visualisation

# For daily data
p_temp <- ggplot() +
  geom_line(data = temp_pred, aes(x = Temperature, y = response), color = "blue", linewidth = 1.4) +
  geom_ribbon(data = temp_pred, aes(x = Temperature, ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "blue") +
  geom_point(data = temp_observed_daily, aes(x = Temperature, y = Männchen_Count), color = "red", alpha = 0.5) +
  labs(
    # x = "Mittlere Tagestemperatur (°C)",
    # y = "Vorhergesagte Anzahl\n der Weibchen pro Tag"
    x = "Daily mean temperature (°C)",
    y = "Predicted female cicada\ncount per day"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20)
  ) +
  geom_text(aes(x = min(temp_pred$Temperature), y = max(temp_pred$response), label = temp_eq_daily),
            hjust = -0.8, vjust = -14, size = 5, color = "black", parse = FALSE)

p_precip <- ggplot() +
  geom_line(data = precip_pred, aes(x = Precipitation, y = response), color = "green", linewidth = 1.4) +
  geom_ribbon(data = precip_pred, aes(x = Precipitation, ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "green") +
  geom_point(data = precip_observed_daily, aes(x = Precipitation, y = Männchen_Count), color = "red", alpha = 0.5) +
  labs(
    # x = "Tagesniederschlag (mm)",
    # y = "Vorhergesagte Anzahl\n der Weibchen pro Tag"
    x = "Daily precipitation (mm)",
    y = "Predicted female cicada\ncount per day"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20)
  ) +
  geom_text(aes(x = min(precip_pred$Precipitation), y = max(precip_pred$response), label = precip_eq_daily),
            hjust = -0.8, vjust = -14, size = 5, color = "black", parse = FALSE)


# For long-term data
p_temp1 <- ggplot() +
  geom_line(data = temp_pred1, aes(x = Temperature, y = response), color = "blue", linewidth = 1.4) +
  geom_ribbon(data = temp_pred1, aes(x = Temperature, ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "blue") +
  geom_point(data = temp_observed_long, aes(x = Temperature, y = Männchen_Count), color = "red", alpha = 0.5) +
  labs(
    x = "Langfristige Mittlere Temperatur (°C)", y = "Vorhergesagte Anzahl\n der Weibchen pro Tag"
    # x = "Long-term mean temperature (°C)",
    # y = "Predicted male cicada\ncount per day"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20)
  ) +
  geom_text(aes(x = min(temp_pred1$Temperature), y = max(temp_pred1$response), label = temp_eq_long_term),
            hjust = -0.8, vjust = -12, size = 5, color = "black", parse = FALSE)

p_precip1 <- ggplot() +
  geom_line(data = precip_pred1, aes(x = Precipitation, y = response), color = "green", linewidth = 1.4) +
  geom_ribbon(data = precip_pred1, aes(x = Precipitation, ymin = asymp.LCL, ymax = asymp.UCL), alpha = 0.2, fill = "green") +
  geom_point(data = precip_observed_long, aes(x = Precipitation, y = Männchen_Count), color = "red", alpha = 0.5) +
  labs(
    x = "Langfristiger mittlerer Niederschlag (mm)", y = "Vorhergesagte Anzahl\n der Weibchen pro Tag"
    # x = "Long-term mean precipitation (mm)",
    # y = "Predicted male cicada\ncount per day"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20)
  ) +
  geom_text(aes(x = min(precip_pred1$Precipitation), y = max(precip_pred1$response), label = precip_eq_long_term),
            hjust = -0.8, vjust = -12, size = 5, color = "black", parse = FALSE)

## Final VIsualisation
finalpl <- grid.arrange(p_temp, p_precip, p_temp1, p_precip1, ncol = 2)
