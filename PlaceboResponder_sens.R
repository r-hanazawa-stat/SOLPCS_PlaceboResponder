

if(TrialName == "EXP"){
  Data <- Data_Origin %>% filter(TRIAL == "LZAM"|TRIAL == "LZAN")
} else if (TrialName == "IDE"){
  Data <- Data_Origin %>% filter(TRIAL == "LFAN"|TRIAL == "LFBC")
} else if (TrialName == "ALL"){
  Data <- Data_Origin %>% filter(TRIAL != "LZAX")
} else{
  Data <- Data_Origin %>% filter(TRIAL == TrialName)
}

Data <- subset(Data, !is.na(Data$MONTH))
Data$MONTH <- as.integer(Data$MONTH)
Data <- subset(Data, !is.na(Data$MMSEBLVALTR))
Data <- Data[complete.cases(Data[,RiskFactor, drop=FALSE]),]

Data$Visit_year <- Data$MONTH/12
Data$bl_Diagnostic <- ifelse(Data$MMSEBLVALTR >= 20, "mild AD", "moderate AD")

Out <- paste0(Outcome, "RN")
DifOutcome <- paste0(Outcome, "CHGBLTR")
BLOutcome <- paste0(Outcome, "BLVALTR")
BL <- paste0("bl_", Outcome)

Data[[Outcome]] <- Data[[Out]]
Data$DifOutcome <- Data[[DifOutcome]]
Data[[BL]] <- Data[[BLOutcome]]

if (Outcome == "MMSE") {
  Data[[Outcome]] <- 30 - Data[[Out]]
  Data$DifOutcome <- -1 * Data$DifOutcome
  Data[[BL]] <- 30 - Data[[BLOutcome]]
}

Data <- subset(Data, !is.na(Data[[BL]]))
Data <- subset(Data, !is.na(Data[[Outcome]]))
Data <- subset(Data, !is.na(Data$Visit_year))
Data <- subset(Data, !is.na(Data$bl_Diagnostic))

Data$DifOutcome[is.na(Data$DifOutcome)] <- 0

Data$ID <- Data$USUBJID
Data <- Data %>% distinct(ID, Visit_year, .keep_all = TRUE)

# No baseline data
IDs_without <- Data %>%
  group_by(ID) %>%
  filter(!any(Visit_year == 0)) %>%
  distinct(ID) %>%
  pull(ID)

Data <- Data %>% filter(!ID %in% IDs_without)
# Exclude only baseline
Data <- Data %>% 
  group_by(USUBJID) %>% 
  filter(n() > 1) %>% 
  ungroup()

Factor <- paste(RiskFactor, collapse = "_")
PredALL <- data.frame()

for (sim in 1:1) {
  
  DataAnalysis <- Data
  
  Data_Train <- Data
  Data_Test <- Data


  #-------------------------------------------------------------------
  # Calculate the initial value of the ordinary differential equation
  #-------------------------------------------------------------------
  
  Temp <- Data_Train %>%
    filter(Visit_year == 0)
  
  F_BaseOutcome <- function(Outcome) {
    
    if (Outcome == "MMSE") {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Min."]
      # Initial <- stats["Median"]
      if (Initial == 0) {
        Initial <- 1
      }
      BaseOutcome <- Initial
    }
    
    else if (Outcome == "CDRSB") {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Min."]
      # Initial <- stats["Median"]
      if (Initial == 0) {
        Initial <- 0.5
      }
      BaseOutcome <- Initial
    }
    
    else {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Min."]
      # Initial <- stats["Median"]
      if (Initial == 0) {
        Initial <- 1
      }
      BaseOutcome <- Initial
    }
    
    return(BaseOutcome)
  }
  
  BaseOutcome <- F_BaseOutcome(Outcome)
  
  
  #--------#
  # Step 1 #
  #--------#
  
  # Data_Train
  # Data_Train1 <- subset(Data_Train, Visit_year != 0)
  Data_Train$TRIAL <- as.factor(Data_Train$TRIAL)
  model <- lmer(DifOutcome ~  0 + bl_Diagnostic:Visit_year + TRIAL:Visit_year + (0 + Visit_year|ID), 
                data = Data_Train, 
                control = lmerControl(optim="Nelder_Mead"),
                REML = FALSE
  )
  
  # fixed_effects <- data.frame(estimate = fixef(model))
  # 
  # list_bl_Diagnostic_df <- data.frame(bl_Diagnostic = sort(unique(DataAnalysis$bl_Diagnostic)))
  # fixed_effect <- cbind(list_bl_Diagnostic_df, fixed_effects)
  # colnames(fixed_effect) <- c("bl_Diagnostic", "Fixed_Effect")
  # random_effects <- ranef(model)$ID
  # random_effect <- data.frame(ID = rownames(random_effects), Random_Effect = random_effects[, "Visit_year"])
  # 
  # 
  # Disease_id <- Data_Train[Data_Train$Visit_year == 0, c("bl_Diagnostic", "ID")]
  # Disease_id <- Disease_id[order(Disease_id$bl_Diagnostic), ]
  # fixed_effect <- fixed_effect[order(fixed_effect$bl_Diagnostic), ]
  # fixed_effect1 <- merge(Disease_id, fixed_effect, by = "bl_Diagnostic")
  # 
  # fixed_effect1 <- fixed_effect1[order(fixed_effect1$ID), ]
  # random_effect <- random_effect[order(random_effect$ID), ]
  # 
  # Est <- merge(fixed_effect1, random_effect, by = "ID")
  # Est$Tilde_Beta <- Est$Fixed_Effect + Est$Random_Effect
  
  # rm(list = c("Disease_id", "fixed_effect", "fixed_effects", "fixed_effect1", 
  #             "list_bl_Diagnostic_df", "model", "random_effect", "random_effects", "Temp"))
  
  Data_Slope_Calc <- Data_Train %>% 
    distinct(ID, bl_Diagnostic, TRIAL) %>% 
    mutate(Visit_year = 1)
  
  Data_Slope_Calc$Fixed_Slope <- predict(model, newdata = Data_Slope_Calc, re.form = NA)
  
  random_effects <- ranef(model)$ID
  Est_Random <- data.frame(ID = rownames(random_effects), Random_Effect = random_effects[, "Visit_year"])
  
  Est <- merge(Data_Slope_Calc, Est_Random, by = "ID")
  Est$Tilde_Beta <- Est$Fixed_Slope + Est$Random_Effect
  
  rm(list = c("model", "random_effects", "Est_Random", "Data_Slope_Calc", "Temp"))
  
  Mean_out <- Data_Train %>%
    group_by(ID) %>%
    summarise(Mean = mean(!!sym(Outcome), na.rm = TRUE)) %>%
    arrange(ID)
  
  Mean_out <- Mean_out[order(Mean_out$ID), ]
  Data_Train <- Data_Train[order(Data_Train$ID), ]
  Est <- Est[order(Est$ID), ]
  Est <- Est %>% select(-Visit_year)
  
  Data_Train <- merge(Data_Train, Est, by = "ID")
  Data_Train <- merge(Data_Train, Mean_out, by = "ID")
  
  
  Temp <- subset(Data_Train, Visit_year == 0)
  
  
  F_clusterdata <- function(Outcome) {
    if (Outcome == "MMSE") {
      Temp <- subset(Temp, subset = Tilde_Beta > 0)
    }
    
    else {
      Temp <- subset(Temp, subset = Tilde_Beta > 0)
    }
    
    return(Temp)
  }
  
  Temp <- F_clusterdata(Outcome)
  
  selected_vars <- c("ID", "Mean", "Tilde_Beta", RiskFactor)
  
  Temp1 <- Temp[, selected_vars]

  
  
    
  # clustering
  # すべての組み合わせを作成し、GMM_Cluster を割り振る
  combination_map <- expand.grid(lapply(Temp1[RiskFactor], unique))
  combination_map$GMM_Cluster <- 1:nrow(combination_map)
  
  # N
  N <- Data_Train %>% 
    filter(Visit_year == 0) %>% 
    group_by(across(all_of(RiskFactor))) %>% 
    summarise(n = n()) %>% 
    ungroup() %>% 
    mutate(proportion = n / sum(n))
  
  # Data に GMM_Cluster を結合（ID 以外の変数でマッチング）
  Temp1 <- merge(Temp1, combination_map, by = RiskFactor, all.x = TRUE)
  
  Cluster <- subset(Temp1, select = c(ID, GMM_Cluster))
  
  Data_Train <- merge(Data_Train, Cluster, by = "ID")
  Data_Test <- merge(Data_Test, Cluster, by = "ID")
  

  rm(list = c("Cluster", "Temp", "Temp1"))

  #--------#
  # Step 2 #
  #--------#
  
  F_RMean <- function(Data_Train, Outcome) {
    if (Outcome == "MMSE") {
      Data_Train$RMean <- ((30 - Data_Train$Mean) * Data_Train$Mean) / 30
    } else if (Outcome == "CDR") {
      Data_Train$RMean <- ((Data_Train$Mean - 18) * Data_Train$Mean) / 18
    } else if (Outcome == "ADAS14") {
      Data_Train$RMean <- ((Data_Train$Mean - 90) * Data_Train$Mean) / 90
    } else if (Outcome == "ADAS12") {
      Data_Train$RMean <- ((Data_Train$Mean - 80) * Data_Train$Mean) / 80
    } else {
      Data_Train$RMean <- ((Data_Train$Mean - 70) * Data_Train$Mean) / 70
    }
    return(Data_Train)
  }
  
  Data_Train <- F_RMean(Data_Train, Outcome)
  
  
  
  Temp <- Data_Test %>% filter(Visit_year == 0)
  
  Cate_summary <- Temp %>% 
    summarise(Min = min(GMM_Cluster), Max = max(GMM_Cluster))
  Min_Cate <- Cate_summary$Min
  Max_Cate <- Cate_summary$Max
  
  # Frequency table
  Visit_freq <- Data_Test %>% count(Visit_year)
  NObs_Visit <- nrow(Visit_freq)
  F_Visit_year <- Visit_freq$Visit_year
  
  # Transpose data and concatenate columns
  Visit1 <- data.frame(t(F_Visit_year))
  Visit2 <- data.frame(COL = paste(Visit1[1, ], collapse = ","))
  
  # Assign concatenated values to Visit
  Visit <- Visit2$COL
  
  
  
  Temp <- Data_Train %>% filter(Visit_year == 0)
  # Sort data by CateG
  Temp <- Temp %>% arrange(GMM_Cluster)
  
  

  
  ### Origin data
  
  Temp_Sample <- Temp
  
  Gamma_Est <- lmer(Tilde_Beta ~ 0 + (0 + RMean|GMM_Cluster), 
                    data = Temp_Sample, 
                    REML = TRUE, 
                    control = lmerControl(optCtrl = list(maxfun = 50000)))
  
  rr <- ranef(Gamma_Est, condVar = TRUE)
  
  Ests <- rr$GMM_Cluster
  
  SEs <- sqrt(as.vector(attr(rr$GMM_Cluster, "postVar")))
  
  Gamma_Params <- data.frame(
    GMM_Cluster = as.integer(rownames(Ests)),
    Estimate = Ests[, "RMean"],
    SE = SEs
  ) %>% 
    mutate(
      Gamma_Lower = Estimate - 1.96 * SE,
      Gamma_Upper = Estimate + 1.96 * SE
    )

  
  #--------#
  # Step 3 #
  #--------#
  
  # Function to set MaxOutcome based on Outcome
  F_MaxOutcome <- function(Outcome) {
    if (Outcome == "MMSE") {
      return(30)
    } else {
      return(0)
    }
  }
  
  MaxOutcome <- F_MaxOutcome(Outcome)
  
  # Initialize data frames
  TrajALL_origin <- data.frame()
  Data_DisTime <- data.frame()
  
  for (CateG in seq(Min_Cate, Max_Cate, 1)) {
    
    # Filter Gamma_Est based on CateG
    Params <- Gamma_Params %>% filter(GMM_Cluster == !!CateG)
    #Gamma_Est_Temp <- Gamma_Est %>% filter(GMM_Cluster == 1)
    
    
    # Define the ODE function
    prog_func <- function(t, c, parm) {
      gam <- parm
      r <- if (Outcome == "MMSE") {
        gam*c*(30-c)/30
      } else if (Outcome == "CDR") {
        gam*c*(c-18)/18
      } else if (Outcome == "ADAS14") {
        gam*c*(c-90)/90
      } else if (Outcome == "ADAS12") {
        gam*c*(c-80)/80
      } else{
        gam*c*(c-70)/70
      }
      return(list(r))
    }
    
    
    # Initial condition

    
    solve_ode_traj <- function(gamma_val) {
      out <- ode(y = BaseOutcome, times = seq(0, MaxTau, by = 1/12),
                 func = prog_func, parms = gamma_val, method = 'lsoda')
      preds <- out[, 2]
      
      if (Outcome == "MMSE") {
        preds[preds > MaxOutcome] <- MaxOutcome
      } else {
        preds[preds < MaxOutcome] <- MaxOutcome
      }
      return(preds)
    }
    
    
    Pred_Mean <- solve_ode_traj(Params$Estimate)
    Pred_Lower_Raw <- solve_ode_traj(Params$Gamma_Lower)
    Pred_Upper_Raw <- solve_ode_traj(Params$Gamma_Upper)
    
    Traj <- data.frame(
      DisTime = seq(0, MaxTau, by = 1/12),
      Pred = Pred_Mean,
      Pred_Lower = pmin(Pred_Lower_Raw, Pred_Upper_Raw),
      Pred_Upper = pmax(Pred_Lower_Raw, Pred_Upper_Raw),
      CateG = CateG
    )
    
    TrajALL_origin <- bind_rows(TrajALL_origin, Traj)
  }  
  
  # AUC データの作成
  AUC_Data_origin <- TrajALL_origin %>%
    mutate(Pred1 = lag(Pred)) %>%
    filter(DisTime != 0) %>%
    mutate(AUC = (Pred1 + Pred) * 1/12 / 2) %>%
    na.omit()
  
  tau_limits_vec <- c(2, 5, 10, 20)
  AUC_Summary_origin <- AUC_Data_origin %>%
    group_by(CateG) %>%
    summarise(AUC = sum(AUC), .groups = "drop")
  AUC_Summary_origin <- map_dfr(tau_limits_vec, function(limit) {
    AUC_Data_origin %>%
      group_by(CateG) %>%
      summarise(tau_limit = limit,
                AUC = sum(AUC[DisTime <= limit], na.rm = T), 
                .groups = "drop")
  })
  
  
  # AUC が最大/最小の CateG を BaseCateG として選択
  Seed1_AUC <- AUC_Summary_origin %>% filter(tau_limit == tau_limits_vec[length(tau_limits_vec)])
  
  # if (Outcome == "MMSE") {
  #   #BaseCateG <- Seed1_AUC %>% filter(AUC == max(AUC)) %>% pull(CateG)
  #   BaseCateG <- Seed1_AUC %>% filter(AUC == min(AUC)) %>% pull(CateG)
  # } else {
  #   #BaseCateG <- Seed1_AUC %>% filter(AUC == min(AUC)) %>% pull(CateG)
  #   BaseCateG <- Seed1_AUC %>% filter(AUC == max(AUC)) %>% pull(CateG)
  # }
  
  BaseCateG <- Seed1_AUC %>% 
    filter(AUC == min(AUC)) %>% 
    pull(CateG)
  
  if(length(BaseCateG) > 1) {
    BaseCateG <- BaseCateG[1]
  }
  
  # BaseCateG の AUC の取得
  Base_AUC_origin <- AUC_Summary_origin %>% filter(CateG == BaseCateG) %>% 
    rename(Base_AUC = AUC, BaseCateG = CateG)
  
  # AUC の比を計算（BaseCateG 以外の CateG に対して比率を求める）
  Ratio_AUC_origin <- AUC_Summary_origin %>% left_join(Base_AUC_origin, by = "tau_limit") %>% 
    mutate(
      Ratio_AUC = ifelse(CateG != BaseCateG, AUC / Base_AUC, NA)
    ) %>%
    filter(!is.na(Ratio_AUC)) %>%  # BaseCateG 自身は除外
    select(tau_limit, CateG, AUC, Ratio_AUC, BaseCateG, Base_AUC)
  
  
  # Seed = 1 の Ratio_AUC の値を保存（CALL SYMPUTX 相当）
  AUC_value_tbl <- Ratio_AUC_origin %>%
    select(CateG, tau_limit, AUC_origin = AUC, AUC_value = Ratio_AUC, Base_AUC_origin = Base_AUC)
  
  
  
  ### Bootstrap
  bootstrap_result <- data.frame()
  ComparisonCateGs <- setdiff(unique(Temp$GMM_Cluster), BaseCateG)
  
  Gamma_Est_list <- list()
  TrajALL_list <- list()
  
  for (subgroup in ComparisonCateGs) {
    subgroup_sampling <- Temp %>% 
      filter(GMM_Cluster %in% c(BaseCateG, subgroup))
    id_pool <- unique(subgroup_sampling$ID)
    group_sizes <- subgroup_sampling %>% 
      distinct(ID, GMM_Cluster) %>% 
      count(GMM_Cluster, name = "Original_N")
    
    for(i in 1:10000){
      set.seed(i)
      
      Sampled_IDs <- group_sizes %>% 
        group_by(GMM_Cluster) %>% 
        summarise(
          Sampled_ID = list(sample(x = id_pool, size = Original_N, replace = TRUE)),
          .groups = "drop"
        ) %>% 
        unnest(Sampled_ID)

      Sampled_IDs <- Sampled_IDs %>%
        group_by(Sampled_ID) %>%
        mutate(SampleInstance = row_number()) %>%
        ungroup() %>%
        mutate(Sample_ID = paste0(Sampled_ID, "_", SampleInstance)) 
      
      Temp_Sample <- Sampled_IDs %>%
        left_join(Temp %>% select(ID , Tilde_Beta, RMean),
                  by = c("Sampled_ID" = "ID")) %>%
        mutate(ID = Sample_ID) %>%  # ID をユニークな Sample_ID に置き換え
        select(ID = Sample_ID, GMM_Cluster, Tilde_Beta, RMean)  # 不要な列を削除してもOK
      
      Gamma_Est <- lmer(Tilde_Beta ~ 0 + (0 + RMean|GMM_Cluster), 
                        data = Temp_Sample, 
                        REML = TRUE, 
                        control = lmerControl(optCtrl = list(maxfun = 50000)))
      
      # Convert the output of lmer to a data frame and retain necessary columns
      Gamma_Ests <- ranef(Gamma_Est)$GMM_Cluster
      Gamma_Est <- data.frame(GMM_Cluster = rownames(Gamma_Ests), 
                              Estimate = Gamma_Ests[, "RMean"])
      
      Gamma_Est_list[[i]] <- Gamma_Est
      
      #--------#
      # Step 3 #
      #--------#
      
      # Function to set MaxOutcome based on Outcome
      F_MaxOutcome <- function(Outcome) {
        if (Outcome == "MMSE") {
          return(30)
        } else {
          return(0)
        }
      }
      
      MaxOutcome <- F_MaxOutcome(Outcome)
      
      # Initialize data frames
      TrajALL <- data.frame()
      Data_DisTime <- data.frame()
      
      for (CateG in c(BaseCateG, subgroup)) {
        
        # Filter Gamma_Est based on CateG
        Gamma_Est_Temp <- Gamma_Est %>% filter(GMM_Cluster == !!CateG)
        #Gamma_Est_Temp <- Gamma_Est %>% filter(GMM_Cluster == 1)
        
        
        # Define the ODE function
        prog_func <- function(t, c, parm) {
          gam <- parm
          r <- if (Outcome == "MMSE") {
            gam*c*(30-c)/30
          } else if (Outcome == "CDR") {
            gam*c*(c-18)/18
          } else if (Outcome == "ADAS14") {
            gam*c*(c-90)/90
          } else if (Outcome == "ADAS12") {
            gam*c*(c-80)/80
          } else{
            gam*c*(c-70)/70
          }
          return(list(r))
        }
        
        
        # Initial condition
        init <- BaseOutcome
        time <- seq(0, MaxTau, by = 1/12)
        parm <- Gamma_Est_Temp$Estimate
        
        ode_res <- ode(
          y = init,
          times = time,
          func = prog_func,
          parms = parm,
          method = 'lsoda'
        )
        
        Traj <- data.frame(DisTime = ode_res[, "time"], Pred = ode_res[, 2])
        
        if (Outcome == "MMSE") {
          Traj$Pred[Traj$Pred > MaxOutcome] <- MaxOutcome
        } else {
          Traj$Pred[Traj$Pred < MaxOutcome] <- MaxOutcome
        }
        
        Traj <- Traj %>% mutate(CateG = CateG)
        TrajALL <- bind_rows(TrajALL, Traj)
      }
      
      TrajALL_list[[i]] <- TrajALL
      
    }
    
    Result_Gamma_Est <- do.call(rbind, lapply(seq_along(Gamma_Est_list), function(i) {
      cbind(Gamma_Est_list[[i]], Seed = i) 
    }))
    
    Result_TrajALL <- do.call(rbind, lapply(seq_along(TrajALL_list), function(i) {
      cbind(TrajALL_list[[i]], Seed = i) 
    }))
    
    # AUC データの作成
    AUC_Data_boot <- Result_TrajALL %>%
      mutate(Pred1 = lag(Pred)) %>%
      filter(DisTime != 0) %>%
      mutate(AUC = (Pred1 + Pred) * 1/12 / 2) %>%
      na.omit()
    
    tau_limits_vec <- c(2, 5, 10, 20)
    AUC_Summary_boot <- AUC_Data_boot %>%
      group_by(Seed, CateG) %>%
      summarise(AUC = sum(AUC), .groups = "drop")
    AUC_Summary_boot <- map_dfr(tau_limits_vec, function(limit) {
      AUC_Data_boot %>%
        group_by(Seed, CateG) %>%
        summarise(tau_limit = limit,
                  AUC = sum(AUC[DisTime <= limit], na.rm = T), 
                  .groups = "drop") %>% 
        ungroup() %>% 
        mutate(sub_compare = subgroup)
    })
    bootstrap_result <- bind_rows(bootstrap_result, AUC_Summary_boot)
  }

# BaseCateG の AUC の取得
Base_AUC_boot <- bootstrap_result %>% filter(CateG == BaseCateG) %>% 
  rename(Base_AUC = AUC, BaseCateG = CateG)

# AUC の比を計算（BaseCateG 以外の CateG に対して比率を求める）
Ratio_AUC_boot <- bootstrap_result %>% left_join(Base_AUC_boot, by = c("Seed", "tau_limit", "sub_compare")) %>% 
  mutate(
    Ratio_AUC = ifelse(CateG != BaseCateG, AUC / Base_AUC, NA)
  ) %>%
  filter(!is.na(Ratio_AUC)) %>%  # BaseCateG 自身は除外
  select(Seed, tau_limit, CateG, AUC, Ratio_AUC, BaseCateG, Base_AUC, sub_compare)

# Seed 2〜1001 に対して、条件に応じて Check を付与 ---
Data_for_PValue <- Ratio_AUC_boot %>%
  left_join(AUC_value_tbl, by = c("CateG", "tau_limit")) %>%
  mutate(
    Check = case_when(
      AUC_value < 1 & Ratio_AUC < AUC_value ~ 1,
      AUC_value > 1 & Ratio_AUC > AUC_value ~ 1,
      TRUE ~ 0
    )
  )

# Seed × CateG ごとに Check の平均（＝p値）を計算 ---
PValue_OneSided <- Data_for_PValue %>%
  group_by(sub_compare, tau_limit, CateG, AUC_origin, Base_AUC_origin, AUC_value) %>%
  summarise(PValue = mean(Check), .groups = "drop")

file_path_combination_map <- paste0(folder_path, "\\combination_map_", Factor, ".csv")
write.csv(combination_map, file=file_path_combination_map, row.names = F,
          fileEncoding = "UTF-8")
file_path_Result_TrajALL <- paste0(folder_path, "\\TrajALL_origin_", Factor, ".csv")
write.csv(TrajALL_origin, file=file_path_Result_TrajALL, row.names = F,
          fileEncoding = "UTF-8")
file_path_Data_for_PValue <- paste0(folder_path, "\\Data_for_PValue_", Factor, ".csv")
write.csv(Data_for_PValue, file=file_path_Data_for_PValue, row.names = F,
          fileEncoding = "UTF-8")
file_path_PValue_OneSided <- paste0(folder_path, "\\PValue_OneSided_", Factor, ".csv")
write.csv(PValue_OneSided, file=file_path_PValue_OneSided, row.names = F,
          fileEncoding = "UTF-8")
file_path_N <- paste0(folder_path, "\\N", Factor, ".csv")
write.csv(N, file=file_path_N, row.names = F, fileEncoding = "UTF-8")

success <- tryCatch({
  source("./plot.R", local = TRUE)
  TRUE
}, error = function(e){
  FALSE
})

keep_objects <- c("Result_TrajALL","Data_for_PValue","PValue_OneSided", "combination_map",
                  "MaxTau", "Data_Origin", "RiskFactor_ls", "Trial_Names",
                  "Outcomes", "tau_limits_vec", "Trial", "RiskFactor")
all_objects <- ls()
remove_objects <- setdiff(all_objects, keep_objects)
rm(list = remove_objects)



}

