# SOLPCS Analysis for Long-Term Cognitive Decline in Alzheimer's Disease

This repository contains the R source code used in the research paper:
**"Applying a Statistical Model-based AI Method to Identify Prognostic Factors for Long-Term Cognitive Decline in Alzheimer’s Disease: Evidence from Pooled Placebo Data of Four Phase III Trials"**

## Overview
This study applies the **Self-Organized Longitudinal Prediction-Classification-Superposition (SOLPCS)** method to predict 20-year cognitive trajectories based on short-term follow-up data from clinical trials. The analysis identifies key prognostic factors (e.g., education, age) associated with the rate of cognitive decline in patients with mild-to-moderate Alzheimer's disease.

## Data Preparation

**1. Obtain Raw Data:**
Researchers must first request access to the "EXPEDITION" and "IDENTITY" trial datasets via the [Vivli platform](https://vivli.org/).

**2. Process Data:**
The analysis scripts expect a processed CSV file named **`AD_covar.csv`** in the `./Data/` directory.
The dataset should be formatted in a **long format** (one row per visit per subject) and must contain:
* **Baseline Prognostic Factors:** (e.g., Age, Sex, Education, APOE status)
* **Longitudinal Cognitive Outcomes:** (MMSE, ADAS-Cog11, ADAS-Cog14, CDR-SB)

*Note: Please refer to the beginning of the R scripts (e.g., `PlaceboResponder_RH_revised.R`) to identify the specific variable names required for the analysis and ensure your dataset matches them.*

## Data Availability
**Important Note:**
Due to the data sharing policy of **Vivli** and the confidentiality of patient information, **individual-level participant data are NOT included in this repository.**

Researchers wishing to replicate the analysis must request access to the following clinical trial datasets via the [Vivli platform](https://vivli.org/):
* **EXPEDITION** (NCT00905372)
* **EXPEDITION2** (NCT00904683)
* **IDENTITY** (NCT00594568)
* **IDENTITY2** (NCT00762411)

## Files Description

This repository includes the following R scripts:

1.  **`PlaceboResponder_RH_revised.R`**
    * The core algorithm of the SOLPCS method. It performs:
        * Step I: Estimation of individual decline rates using Linear Mixed-effects Models (LMM).
        * Step II: Estimation of the rate parameter ($\gamma$) and its standard error.
        * Step III: Prediction of long-term trajectories using Ordinary Differential Equations (ODEs) and calculation of 95% confidence intervals.

2.  **`Conduct_for_PlaceboResponder_RH_revised.R`**
    * The main execution script. It sets up the analysis parameters (e.g., outcomes, risk factors) and runs the core algorithm iteratively.

3.  **`PlaceboResponder_RH_sensitivity.R`**
    * The script for **sensitivity analysis** to address trial heterogeneity. It incorporates 'trial' as a fixed effect in the Step I mixed-effects model to verify the robustness of the findings.

4.  **`plot_RH_revised_20250807.R`**
    * The visualization script for generating the trajectory plots (Figures 1-4) with 95% confidence intervals (shaded ribbons), using the Okabe-Ito color palette for accessibility.

## System Requirements & Dependencies

The code was developed and tested using **R version 4.3.1**.
The following R packages are required:

```r
install.packages(c("tidyverse", "lme4", "deSolve", "scales", "patchwork", "gtsummary", "DiagrammeR"))

## How to Run

1.  **Prepare Data:** Obtain the datasets from Vivli and place the processed CSV file (e.g., `AD_covar.csv`) in a directory named `./Data/` (or update the path in the scripts).
2.  **Run Analysis:** Open `Conduct_for_PlaceboResponder_RH_revised.R` in RStudio and run the script.
3.  **Generate Plots:** After the analysis data is saved, run `plot_RH_revised_20250807.R` to produce the figures.

## License
This project is licensed under the MIT License.
