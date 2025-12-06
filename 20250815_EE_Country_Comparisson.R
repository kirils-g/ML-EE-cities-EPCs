###Libraries  ###
libs <- c(
  "sf", "FNN", "caret", "tidyverse", "data.table", "terra", "GGally", "car", "smotefamily", "randomForest", "nnet", "MASS", "lme4", "lmerTest", 'performance', 'brms', 'spdep'
)
installed_libs <- libs %in% rownames(
  installed.packages()
)
if(any(installed_libs == F)){
  install.packages(
    libs[!installed_libs]
  )
}
invisible(lapply(libs, library, character.only = T))

### Functions ###

z_val_nr <- function(rst, na.rm=TRUE) {
  r_mean <- global(rst, "mean", na.rm = na.rm)[,1]
  r_std <- global(rst, "sd", na.rm = na.rm)[,1]
  z_rst <- (rst - r_mean) / r_std
  return(z_rst)
}

knn_mean_distance_fnn <- function(point_data, k = 4) {
  coords <- st_coordinates(point_data)
  knn_result <- FNN::get.knnx(
    data = coords,
    query = coords,
    k = k + 1 
  )
  neighbor_distances <- knn_result$nn.dist[, 2:(k+1)]
  mean_distances <- rowMeans(neighbor_distances)
  point_data$mean_knn_distance <- mean_distances
  return(point_data)
}

extract_raster_means <- function(rst, polygons) {
  extracted_values <- terra::extract(rst, polygons, fun="mean", exact=TRUE)
  polygons$mean_value <- extracted_values[,2]
  return(polygons)
}

metrics_calc_clas <- function(classified_values, testing_values) {
  Mean_AE <- mean(abs(classified_values$est_value-testing_values$eta_kek_val)) #Mean absolute error
  Median_AE <- median(abs(classified_values$est_value-testing_values$eta_kek_val)) #Median absolute error
  RMSE <- sqrt(sum((classified_values$est_value-testing_values$eta_kek_val)^2) / nrow(testing_values)) #Root mean squared error
  MAD <- 1.483*median(abs(classified_values$est_value - median(testing_values$eta_kek_val))) #Median absolute deviance
  MAPE <- 100*median(abs((testing_values$eta_kek_val-classified_values$est_value)/testing_values$eta_kek_val)) #Mean absolute percentage error
  cat("MAE: ", round(Mean_AE,2), " Median AE: ", round(Median_AE, 2), " RMSE: ", round(RMSE, 2), " MAD: ", round(MAD,2), " MAPE: ", round(MAPE,2), "%")
}

enhanced_metrics_calc <- function(predicted_values, actual_values, model_name = "Model") {
  
  # Handle different input formats
  if(is.data.frame(predicted_values)) {
    if("est_value" %in% names(predicted_values)) {
      pred <- predicted_values$est_value
    } else {
      # If it's a data frame but no est_value column, assume it's the actual values
      pred <- predicted_values[[1]]  # Take first column
    }
  } else {
    pred <- predicted_values
  }
  
  if(is.data.frame(actual_values)) {
    if("eta_kek_val" %in% names(actual_values)) {
      actual <- actual_values$eta_kek_val
    } else {
      actual <- actual_values[[1]]  # Take first column
    }
  } else {
    actual <- actual_values
  }
  
  # Check if we need to swap (common mistake: passing actual, predicted instead of predicted, actual)
  if(length(pred) != length(actual)) {
    stop("Predicted and actual values must have the same length")
  }
  
  # Basic metrics
  MAE <- mean(abs(pred - actual))
  Median_AE <- median(abs(pred - actual))
  RMSE <- sqrt(mean((pred - actual)^2))
  
  # Additional robust metrics
  MAD <- mad(actual - pred)  # More robust MAD calculation
  MAPE <- 100 * mean(abs((actual - pred) / actual), na.rm = TRUE)
  
  # New metrics
  R_squared <- cor(pred, actual)^2
  Mean_Error <- mean(pred - actual)  # Bias
  SD_Error <- sd(pred - actual)      # Standard deviation of errors
  
  # Symmetric MAPE (better for values near zero)
  sMAPE <- 100 * mean(2 * abs(pred - actual) / (abs(pred) + abs(actual)), na.rm = TRUE)
  
  # Mean Absolute Scaled Error (MASE) - requires seasonal data
  # MASE <- mean(abs(pred - actual)) / mean(abs(diff(actual)), na.rm = TRUE)
  
  # Quantile-based metrics
  Q1_Error <- quantile(abs(pred - actual), 0.25)
  Q3_Error <- quantile(abs(pred - actual), 0.75)
  IQR_Error <- Q3_Error - Q1_Error
  
  # Maximum absolute error
  Max_AE <- max(abs(pred - actual))
  
  # Normalized metrics
  NRMSE <- RMSE / (max(actual) - min(actual))  # Normalized RMSE
  NMAE <- MAE / mean(actual)  # Normalized MAE
  
  # Create results data frame
  results <- data.frame(
    Metric = c("MAE", "Median_AE", "RMSE", "MAD", "MAPE", "sMAPE", 
               "R_squared", "Mean_Error", "SD_Error", "Max_AE", 
               "Q1_Error", "Q3_Error", "IQR_Error", "NRMSE", "NMAE"),
    Value = c(MAE, Median_AE, RMSE, MAD, MAPE, sMAPE, 
              R_squared, Mean_Error, SD_Error, Max_AE, 
              Q1_Error, Q3_Error, IQR_Error, NRMSE, NMAE)
  )
  
  # Print formatted results
  cat("\n", paste(rep("=", 50), collapse=""), "\n")
  cat("Performance Metrics for:", model_name, "\n")
  cat(paste(rep("=", 50), collapse=""), "\n")
  
  cat("ACCURACY METRICS:\n")
  cat(sprintf("  MAE:        %.3f\n", MAE))
  cat(sprintf("  Median AE:  %.3f\n", Median_AE))
  cat(sprintf("  RMSE:       %.3f\n", RMSE))
  cat(sprintf("  R²:         %.3f\n", R_squared))
  
  cat("\nROBUST METRICS:\n")
  cat(sprintf("  MAD:        %.3f\n", MAD))
  cat(sprintf("  Q1 Error:   %.3f\n", Q1_Error))
  cat(sprintf("  Q3 Error:   %.3f\n", Q3_Error))
  cat(sprintf("  IQR Error:  %.3f\n", IQR_Error))
  
  cat("\nPERCENTAGE METRICS:\n")
  cat(sprintf("  MAPE:       %.2f%%\n", MAPE))
  cat(sprintf("  sMAPE:      %.2f%%\n", sMAPE))
  
  cat("\nBIAS & SPREAD:\n")
  cat(sprintf("  Mean Error: %.3f\n", Mean_Error))
  cat(sprintf("  SD Error:   %.3f\n", SD_Error))
  cat(sprintf("  Max AE:     %.3f\n", Max_AE))
  
  cat("\nNORMALIZED METRICS:\n")
  cat(sprintf("  NRMSE:      %.3f\n", NRMSE))
  cat(sprintf("  NMAE:       %.3f\n", NMAE))
  
  return(results)
}


### Data preparation ###
B <- sf::st_read("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/etak_ehr_hooned.gpkg")
R <- sf::st_read("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/Tartu_Tallinn_Narva_Parnu.gpkg")
Tallinn <- terra::rast("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/Tallinn_Downscaled_LST_usingS2_10m_2024_03_06.tif")
Tartu <- terra::rast("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/TARTU_20250223_10m_LST.tif")
Parnu <- terra::rast("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/Parnu_LST_10_m_LC08_20250317.tif")
Narva <- terra::rast("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Data/Working/NARVA_20250327_10m_LST_4.tif")

#Br <- B[B$kaos_kood_peamine %in% c('11221', '11222'),]
#table(!is.na(Br$energiaklass))
#table(Br$energiaklass %in% c('A', 'B', 'C'))

RB <- B[B$kaos_kood_peamine %in% c('11101','11102', '11103', '11211', '11212', '11221', '11222'),]
CRB <- sf::st_intersection(RB,R)
CRB <- sf::st_transform(CRB, crs=4326)

Tallinn_z <- z_val_nr(Tallinn)
Tartu_z <- z_val_nr(Tartu)
Parnu_z <- z_val_nr(Parnu)
Narva_z <- z_val_nr(Narva)

CRB_TL <- CRB[CRB$FIRST_asus=='Tallinn',]
CRB_TT <- CRB[CRB$FIRST_asus=='Tartu linn',]
CRB_PN <- CRB[CRB$FIRST_asus=='Pärnu linn',]
CRB_NV <- CRB[CRB$FIRST_asus=='Narva linn',]

CRB_TL <- extract_raster_means(Tallinn_z, CRB_TL)
CRB_TT <- extract_raster_means(Tartu_z, CRB_TT)
CRB_PN <- extract_raster_means(Parnu_z, CRB_PN)
CRB_NV <- extract_raster_means(Narva_z, CRB_NV)

CRB <- rbind(CRB_TL, CRB_TT, CRB_PN, CRB_NV)

CRB$Lon <- sf::st_coordinates(sf::st_centroid(CRB))[,1]
CRB$Lat <- sf::st_coordinates(sf::st_centroid(CRB))[,2]
CRB <- sf::st_drop_geometry(CRB)
CRB <- sf::st_as_sf(CRB, coords=c('Lon', 'Lat'), crs=4326)
CRB <- sf::st_transform(CRB, crs = 3301)
CRBd <- knn_mean_distance_fnn(CRB)

CRBd$Housing_Type <- dplyr::case_when(
  CRBd$kaos_kood_peamine %in% c('11101', '11102', '11103') ~ 1, #Detached dwelling
  CRBd$kaos_kood_peamine %in% c('11211', '11212') ~ 2, #Duplexes
  CRBd$kaos_kood_peamine %in% c('11221', '11222') ~ 3, #Multi-apartment housing
)

CRBd_n <- CRBd[CRBd$Housing_Type %in% c(1,2,3),]

epc <- data.table::fread("C:/Users/kiril/UT_Research/2024_06_Tallinn_building_cons/QGIS/Data/Ehitise energiaklassi andmed.csv")
epc$ehr_gid <- as.character(epc$ehr_kood)
CRBde <- dplyr::left_join(CRBd, epc[,c('ehr_gid','eta_kek_val')], by='ehr_gid')
CRBdee <- CRBde |>
  dplyr::mutate(e_c = ifelse(!is.na(eta_kek_val), eta_kek_val, dplyr::case_when(
    Housing_Type %in% c(2,3) ~ dplyr::case_when(energiaklass == 'A' ~ 105,
                                                energiaklass == 'B' ~ (106 + 125)/2,
                                                energiaklass == 'C' ~ (126 + 150)/2,
                                                energiaklass == 'D' ~ (151 + 180)/2,
                                                energiaklass == 'E' ~ (181 + 220)/2,
                                                energiaklass == 'F' ~ (221 + 280)/2,
                                                energiaklass == 'G' ~ (281 + 340)/2,
                                                energiaklass == 'H' ~ 341),
    Housing_Type == 1 ~dplyr::case_when(energiaklass == 'A' ~ 145,
                                        energiaklass == 'B' ~ (146 + 165)/2,
                                        energiaklass == 'C' ~ (166 + 185)/2,
                                        energiaklass == 'D' ~ (186 + 235)/2,
                                        energiaklass == 'E' ~ (236 + 285)/2,
                                        energiaklass == 'F' ~ (286 + 350)/2,
                                        energiaklass == 'G' ~ (351 + 420)/2,
                                        energiaklass == 'H' ~ 421)
    )
  )
)
CRBdee$Lon <- sf::st_coordinates(CRBdee)[,1]
CRBdee$Lat <- sf::st_coordinates(CRBdee)[,2]

CRBdee <- sf::st_drop_geometry(CRBdee)

CRBd_simp <- CRBdee[,c('ehr_gid','eta_kek_val', 'energiaklass', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                     'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat', 'e_c')]

CRBd_simp_1 <- CRBd_simp[(CRBd_simp$eta_kek_val <= 380 & CRBd_simp$Housing_Type %in% c(2,3))|(CRBd_simp$eta_kek_val<=460 & CRBd_simp$Housing_Type==1),]

CRBd_train_reg <- CRBd_simp_1[!is.na(CRBd_simp_1$eta_kek_val), c('eta_kek_val', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                                     'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]

CRBd_train_class <- CRBd_simp[!is.na(CRBd_simp$energiaklass),]

CRBd_for_merge <-CRBd_simp[!is.na(CRBd_simp$eta_kek_val),]
CRBd_for_training <- CRBd_simp[is.na(CRBd_simp$eta_kek_val), c('ehr_gid', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                                               'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]

### Training - Regression ###
set.seed(123456)
CRBd_train_reg <- CRBd_train_reg[complete.cases(CRBd_train_reg),]
cv <- caret::trainControl(method = "repeatedcv", number = 5, repeats = 3)
tr_ind <- caret::createDataPartition(y=CRBd_train_reg$eta_kek_val, p=0.9, list=FALSE)
tr_set <- CRBd_train_reg[tr_ind,]
test_set <- CRBd_train_reg[-tr_ind,]

rf_cons_model_smote <- caret::train(
  eta_kek_val~.,
  data = tr_set,
  method = 'rf',
  trControl = cv,
  metric = 'RMSE'
)

print(rf_cons_model_smote)
v_im <- caret::varImp(rf_cons_model_smote, scale=FALSE)$importance
v_im <- data.frame(variables=row.names(v_im), importance=v_im$Overall)

plot(v_im$importance)

rf_c_1 <- as.data.frame(predict(rf_cons_model_smote,
                                test_set[,c('Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                            'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]))

test_set_reg_1 <- cbind(rf_c_1, test_set)
colnames(test_set_reg_1)[1] <- 'est_value'
rf_clas_res <- metrics_calc_clas(test_set_reg_1, test_set)
#MAE:  33.74  Median AE:  19.76  RMSE:  61.03  MAD:  44.33  MAPE:  11.67 % - with e_c
#MAE:  38.21  Median AE:  19.12  RMSE:  126.2  MAD:  35.29  MAPE:  13.06 % - with eta_kek_val
#MAE:  32.04  Median AE:  20.76  RMSE:  48.55  MAD:  33.38  MAPE:  13.7 % - eta_kek_val


saveRDS(rf_cons_model_smote, "C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Models/2025_06_24_Model_RF_REG.rds")

for_predictions <- CRBd_for_training[complete.cases(CRBd_for_training),]
predictions <- cbind(for_predictions, data.frame(predict(rf_cons_model_smote, for_predictions[,c('Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                                                                              'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')])))
colnames(predictions)[colnames(predictions) == "predict.rf_cons_model_smote..for_predictions...c..Housing_Type..."] <- 'eta_kek_val'
predictions$Origin <- 'Predicted'
CRBd_for_merge$Origin <- 'From Building Information Registry'

all_data_for_study <- rbind(CRBd_for_merge[,c('ehr_gid', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                              'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat', 'eta_kek_val', 'Origin')], predictions)
data.table::fwrite(all_data_for_study, "C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Results/2025_06_24_Modelling_results_buildings.csv")



enhanced_metrics_calc(test_set_reg_1, test_set)

### Average Neural Network Model
avnnet_grid <- expand.grid(
  size = c(5, 10, 15, 20, 25, 30),     # Hidden units
  decay = c(0.001, 0.01, 0.1, 0.2, 0.5), # Weight decay
  bag = c(TRUE)                # Use bagging
)

avnnet_model <- caret::train(
  eta_kek_val ~ .,
  data = tr_set,
  method = 'avNNet',
  trControl = cv,
  tuneGrid = avnnet_grid,
  metric = 'RMSE',
  linout = TRUE,
  trace = FALSE,
  maxit = 1000,
  repeats = 5 
)

rf_c_2 <- as.data.frame(predict(avnnet_model,
                                test_set[,c('Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                            'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]))

test_set_reg_2 <- cbind(rf_c_2, test_set)
colnames(test_set_reg_2)[1] <- 'est_value'
rf_clas_res <- metrics_calc_clas(test_set_reg_2, test_set)

saveRDS(avnnet_model, "C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Models/2025_06_24_Model_AvNET_REG.rds")

enhanced_metrics_calc(test_set_reg_2, test_set)


predictions <- data.table::fread("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Results/2025_06_24_Modelling_results_buildings.csv")
eis <- sf::st_read("C:/Users/kiril/UT_Research/2024_05_KredeX/Intermediate_files/KredeX_Points_All.gpkg") |>
  sf::st_drop_geometry()

eis_s <- eis[,c('ehr_kood', 'KredEx')]
colnames(eis_s)[1] <- 'ehr_gid'
eis_s$ehr_gid <- as.character(eis_s$ehr_gid)

predictions_with_eis <- dplyr::left_join(predictions, eis_s, by = 'ehr_gid', relationship = "many-to-many")
predictions_with_eis <- predictions_with_eis[!duplicated(predictions_with_eis[,c('ehr_gid')]), ]


### Training - Classification ###
set.seed(123456)
cv <- caret::trainControl(method = "repeatedcv", number = 5, repeats = 3)
tr_ind <- caret::createDataPartition(y=CRBd_train_class$energiaklass, p=0.9, list=FALSE)
tr_set <- CRBd_train_class[tr_ind,]
test_set <- CRBd_train_class[-tr_ind,]

tr_smote <- tr_set[, c('energiaklass', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                       'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]

tr_smote <- tr_smote[complete.cases(tr_smote),]
test_set <- test_set[complete.cases(test_set),]

tr_smote$energiaklass <- as.factor(tr_smote$energiaklass)

test_set_class <- test_set[, c('Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value','mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]
test_set_reg <- test_set[, c('e_c', 'Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value','mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')]

while(any(table(tr_smote$energiaklass)<750)){
  tr_set_smote <- smotefamily::SMOTE(tr_smote[,c('Housing_Type', 'esmane_kasutus', 'suletud_netopind', 'mean_value', 
                                                 'mean_knn_distance', 'max_korruste_arv', 'ehitisalune_pind', 'Lon', 'Lat')], 
                                     tr_smote$energiaklass, K=4, dup_size=1)
  tr_smote <- tr_set_smote$data
  names(tr_smote)[names(tr_smote) == "class"] <- "energiaklass"
}

rf_cons_model_smote <- caret::train(
  energiaklass~.,
  data = tr_smote,
  method = 'rf',
  trControl = cv,
  metric = 'Accuracy'
)

print(rf_cons_model_smote)
v_im <- caret::varImp(rf_cons_model_smote, scale=FALSE)$importance
v_im <- data.frame(variables=row.names(v_im), importance=v_im$Overall)

rf_c <- as.data.frame(predict(rf_cons_model_smote, test_set_class))
test_set_reg$energiaklass <- rf_c
test_set_reg$est_value <- dplyr::case_when(
  test_set_reg$Housing_Type %in% c(2,3) ~ dplyr::case_when(test_set_reg$energiaklass == 'A' ~ 105,
                                                           test_set_reg$energiaklass == 'B' ~ (106 + 125)/2,
                                                           test_set_reg$energiaklass == 'C' ~ (126 + 150)/2,
                                                           test_set_reg$energiaklass == 'D' ~ (151 + 180)/2,
                                                           test_set_reg$energiaklass == 'E' ~ (181 + 220)/2,
                                                           test_set_reg$energiaklass == 'F' ~ (221 + 280)/2,
                                                           test_set_reg$energiaklass == 'G' ~ (281 + 340)/2,
                                                           test_set_reg$energiaklass == 'H' ~ 341),
  test_set_reg$Housing_Type == 1 ~dplyr::case_when(test_set_reg$energiaklass == 'A' ~ 145,
                                                   test_set_reg$energiaklass == 'B' ~ (146 + 165)/2,
                                                   test_set_reg$energiaklass == 'C' ~ (166 + 185)/2,
                                                   test_set_reg$energiaklass == 'D' ~ (186 + 235)/2,
                                                   test_set_reg$energiaklass == 'E' ~ (236 + 285)/2,
                                                   test_set_reg$energiaklass == 'F' ~ (286 + 350)/2,
                                                   test_set_reg$energiaklass == 'G' ~ (351 + 420)/2,
                                                   test_set_reg$energiaklass == 'H' ~ 421)
)

cat("Random forest: classification")
rf_clas_res <- metrics_calc_clas(test_set_reg, test_set_reg)
#MAE:  33.93  Median AE:  17.5  RMSE:  58.72  MAD:  51.91  MAPE:  11.4 %
histogram(abs(test_set_reg$est_value-test_set_reg$e_c))


data_for_cleaning <- data.table::fread("C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Results/2025_06_24_Modelling_results_buildings.csv")
clean <- data_for_cleaning[!duplicated(data_for_cleaning[,c('ehr_gid')]),]
data.table::fwrite(clean, "C:/Users/kiril/UT_Research/2025_05_Tallinn_Tartu_Parnu_Narva/Results/2025_07_03_Modelling_results_buildings_clean.csv")
