# Cicada-GLMM-analysis

This repository contains the full analysis pipeline for modeling the abundance of the *Pentastiridius leporinus* (reed glass-winged cicada) in southwest Germany using **Generalized Linear Mixed Models (GLMMs)**.  
The analysis evaluates how **daily and long-term temperature and precipitation**, as well as **future climate scenarios (RCP2.6, RCP4.5, RCP8.5)**, influence daily cicada populations.

This work supports the manuscript:  
**“Influence of weather and climate extremes on the abundance of reed glass-winged cicadas in southwest Germany.Dependence of the Abundance of Reed Glass-Winged Cicadas (Pentastiridius leporinus (Linnaeus, 1761)) on Weather and Climate in the Upper Rhine Valley, Southwest Germany.”**

---
##  Overview

This repository includes  scripts for:

- Preparing climate and ecological datasets  
- Fitting GLMMs with nonlinear climate predictors  
- Projecting future cicada abundance under multiple climate scenarios  
- Generating quadratic response curves for temperature and precipitation  
- Visualisation of Cicada projections

All scripts are written in **R** and structured for reproducibility.
---

## Repository Structure
```
Cicada-GLMM-analysis/
│
├── Prediction Original.R
├── Prediction Refactored Version.R
├── Prediction Plots.R
├── Quadratic plots.R
│
└── README.md
```

### Prediction Original.R
- Full workflow including dataset merging, preprocessing, GLMM fitting, and RCP projections.

### Prediction Refactored Version.R
- Clean and modular version of the workflow  
- Automated looping through RCP scenarios  
- More efficient, easier to update, and GitHub-ready

### Prediction Plots.R
- Produces figures for male and female cicada projections  
- Includes confidence intervals and aggregated study-area trends

### Quadratic plots.R
- Generates observed + predicted nonlinear response curves for temperature and precipitation  
- Includes long-term and short-term climate effects

---

## Methods Summary

- **Model type:** GLMM (Negative Binomial; `glmmTMB`)  
- **Prediction variables:** male (“Männchen”) and female (“Weibchen”) cicada counts  
- **Predictors:**  
  - Daily temperature (tas)  
  - Daily precipitation (pr)  
  - Quadratic weather effects  
- **Random effects:**  
  - Year, Month, Location (Standort), and Climate Region (Klimaregion)  
- **Offsets:**  
  - Dayinterval (log-transformed)  
- **Climate Scenarios:**  
  - RCP2.6, RCP4.5, RCP8.5  
  - GCM-RCM with multiple ensemble members

---

##  Required R Packages

```
readxl, writexl, openxlsx, MuMIn, lme4, ggplot2, sjPlot, emmeans,
dplyr, MASS, nnet, glmnet, caret, gridExtra, cowplot, stringr,
glmmTMB, forecast, prophet, car, performance, DHARMa, lubridate,
tidyr, zoo, sf, ggspatial
```

---

##  Running the Analysis

### 1. Clone the repository
```
git clone https://github.com/SaiKiranKakarla32/Cicada-GLMM-analysis.git
```

### 2. Open R / RStudio

### 3. Set your input data directories inside the scripts:
```
data_dir_daily  <- "path/to/daily_climate_data"
data_dir_cicada <- "path/to/cicada_data"
data_dir_RCP    <- "path/to/projection_data"
```

### 4. Run the refactored prediction workflow:
```
source("Prediction Refactored Version.R")
```

### 5. Generate projection plots:
```
source("Prediction Plots.R")
```

### 6. Generate quadratic temperature/precipitation curves:
```
source("Quadratic plots.R")
```

---
## Outputs

The scripts produce:

- GLMM model summaries  
- Projected monthly cicada abundance (2020–2100)  
- Confidence intervals for all RCP scenarios  
- Regional and study-area aggregate time series  
- Nonlinear temperature and precipitation curves  
---

##  Author
**Sai Kiran Kakarla**  
Researcher in climate–ecological modeling and statistical analysis  
GitHub: https://github.com/SaiKiranKakarla32
