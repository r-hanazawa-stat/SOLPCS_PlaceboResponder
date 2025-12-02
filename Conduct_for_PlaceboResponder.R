

# rm(list = ls())

library(dplyr)
library(tidyr)
library(lme4)
library(mclust)
library(deSolve)
library(purrr)
library(writexl)
library(survey)
library(scales)
library(ggplot2)



MaxTau <- 20 # prediction period (set to 60 in the paper)


Data_Origin <- read.csv("./Data/AD_covar.csv", header = TRUE)
Data_Origin <- Data_Origin %>%
  mutate(TRIAL = substr(USUBJID, 1, 4)) %>%
  mutate(TRTG = case_when(
    TRT == "Placebo" ~ 0,
    TRUE ~ 1
  ),
  ALL = 1)


Data_Origin <- Data_Origin %>%
  filter(TRTG == 0) # Placebo = 0, Treatment = 1 

# For program check
# RiskFactor_ls <- list(
#   c("APOEGNPRSNFLG")
# )
# RiskFactor_ls <- list(
#   c("DURDISONSYR_3.9_", "SEX", "ADAS11BL_21_"),
#   c("DURDISONSYR_3.9_", "SEX", "APOEGNPRSNFLG"),
#   c("DURDISONSYR_3.9_", "ADAS11BL_21_", "APOEGNPRSNFLG"),
#   c("SEX", "ADAS11BL_21_", "APOEGNPRSNFLG"),
#   c("DURDISONSYR_3.9_", "SEX", "ADAS11BL_21_", "APOEGNPRSNFLG"),
#   c("DURDIAGYR_1.6_", "MMSE_20_")
# )
# RiskFactor_ls <- list(
#   c("APOEGNPRSNFLG"), c("SEX"), c("EDC_13_"), c("DURDIAGYR_1.6_"),
#   c("DURDISONSYR_3.9_"), c("AGE_74_"), c("MMSE_20_"), c("ADAS11BL_21_"),
#   c("ADAS14BL_33_"), c("CDRBL_5_")
# )
# RiskFactor_ls <- list(
#   c("EDC_13_", "AGE_74_", "MMSE_20_")
# )
RiskFactor_ls <- list(
  c("APOEGNPRSNFLG"), c("SEX"), c("EDC_13_"), c("DURDIAGYR_1.6_"),
  c("DURDISONSYR_3.9_"), c("AGE_74_")
)


# RiskFactor_vec <- c("APOEGNPRSNFLG", "SEX", "EDC_13_", "DURDIAGYR_1.6_",
#                     "DURDISONSYR_3.9_", "AGE_74_", "MMSE_20_", "ADAS11BL_21_",
#                     "ADAS12BL_30_", "ADAS14BL_33_", "CDRBL_5_") # Risk factors

# Trial_Names <- c("LZAM", "LZAN", "LFAN", "LFBC", "EXP", "IDE", "ALL")
# Trial_Names <- c("EXP", "IDE", "ALL")

Trial_Names <- c("ALL")
# Outcomes <- c("MMSE")
Outcomes <- c("MMSE", "ADAS11", "ADAS14", "CDR")
tau_limits_vec <- c(2, 5, 10, 20) # Period for calculating AUC


for(lsn in 1:length(RiskFactor_ls)) {
  # lsn <- 1
  RiskFactor <- RiskFactor_ls[[lsn]]
  for(Trial in Trial_Names){
    # Trial <- "ALL"
    for(O in Outcomes){
      # O <- "CDR"
      # folder_path <- paste0("V:\\HS\\Result\\Treatment_", Trial, "_", O) # Create New Folder
      folder_path <- paste0("./Result/Placebo_Multi_", Trial, "_", O) # Create New Folder
      
      if(!dir.exists(folder_path)){
        dir.create(folder_path, recursive = TRUE)
      }
      
      TrialName <- Trial
      Outcome <- O
      
      success <- tryCatch({
        source("./PlaceboResponder.R", local = TRUE)
        TRUE
      }, error = function(e){
        FALSE
      })
      
      if(!success){
        next
      }
    }
  }
}
