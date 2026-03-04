# R script for: Predicting the spatial distribution
# and density of kelp-grazing urchin Strongylocentrotus
# droebachiensis to estimate biomass across northern Norway.

# Charles P. Lavin 1*, Hege Gundersen 1, Pernilla Carlsson 2, Camilla W. Fagerli 1
# 1 Norwegian Institute for Water Research (NIVA), 0579 Oslo, Norway
# 2 Norwegian Institute for Water Research (NIVA), 9007 Tromsø, Norway
# * Corresponding author: Charles P. Lavin (charles.lavin@niva.no)	


# Species Distribution Models

# Set wd to location of this file
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
getwd()

# set encoding to UTF-8
options(encoding = "UTF-8")
Sys.setlocale("LC_CTYPE", "en_US.UTF-8")

# Load required packages
library(terra)
library(tidyr)
library(dplyr)
library(tidyr)
library(caret)
library(geodata)
library(sdmpredictors)
library(fuzzySim)
library(leaflet)
library(sf)
library(blockCV)
library(rnaturalearth)
library(rnaturalearthdata)
library(dismo)
library(maxnet)
library(randomForest)
library(corrplot)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(modEvA)
library(blockCV)
library(raster)
library(gam)
library(maxnet)
library(gbm)
library(randomForest)
library(terra)
library(PRROC)
library(fmsb)
library(RColorBrewer)
library(viridis)
library(remap)


# Troms & Finnmark political boundaries
troms_finnmark <- gadm("Norway", level = 1, path=tempdir())
troms_finnmark <- troms_finnmark[troms_finnmark$NAME_1 %in% c("Troms", "Finnmark"), ]

# loading raster layer of data delimited to topo 20 m depth
env <- rast("Raster_layer_final_Troms_Finnmark_new.tif")
crs(env)
# see layers of env
names(env)

# aggregate to 500 m resolution
env <- aggregate(env, fact = 20, fun = mean, na.rm = TRUE)


# Adding occurrence points from our sampling data
load("UrchMod_data.RData")

# creating coordinates matrix from UrchMod data
names(UrchMod)[names(UrchMod) == "new_X"] <- "X"
names(UrchMod)[names(UrchMod) == "new_Y"] <- "Y"

# find unique sampling points
nrow(UrchMod)
unique_sampling_points <- unique(UrchMod[, c("X", "Y")])
nrow(unique_sampling_points)

# create S_dro df, delimiting to unique sampling points
S_dro <- UrchMod %>%
  distinct(X, Y, .keep_all = TRUE) %>%
  drop_na()

nrow(S_dro)
coordinates <- as.matrix(S_dro[, c("X", "Y")])

# Create a SpatVector object from the coordinates
points <- vect(coordinates, crs = "EPSG:32633")
head(S_dro)

# plot S_dro in leaflet, using Longitude and Latitude
#leaflet(data = S_dro) %>%
#  addTiles() %>%
#  addCircleMarkers(
#    lng = ~longitude_wgs84,
#    lat = ~latitude_wgs84,
#    radius = 3,
#    color = "blue",
#    stroke = FALSE,
#    fillOpacity = 0.8)


## creating a delimited modelling area using a buffer distance of 10 km
pres_buff <- aggregate(buffer(points, width = 10000))

mod_region <- pres_buff
crs(mod_region)
crs(troms_finnmark)

## crop mod_region to Troms and Finnmark
troms_finnmark_reproj <- project(troms_finnmark, crs(mod_region))

plot(troms_finnmark_reproj)
plot(mod_region, border="red", add = TRUE)

mod_region_counties <- crop(mod_region, troms_finnmark_reproj)
plot(mod_region_counties)
crs(mod_region_counties)
crs(env)

## Plot the modelling region
plot(troms_finnmark_reproj)
plot(mod_region_counties, col = "lightgrey", border = "black", add = TRUE)
plot(pres_buff, border = "blue", add = TRUE)
points(S_dro[, c("X", "Y")], pch = 20, col = "red")


## Crop and mask the env raster to the modelling region
env_calib <- crop(env, mod_region_counties, mask = TRUE)
crs(env_calib)

## Check the result
plot(env_calib[[1]])
plot(mod_region_counties, border = "blue", lwd = 1, add = TRUE)
plot(troms_finnmark_reproj, add = TRUE)
points(S_dro[, c("X", "Y")], pch = 20, cex = 0.5, col = "red")






# Supplementary Figure 3
#Convert the modeling region to WGS1984
mod_region_counties_wgs84 <- project(mod_region_counties, "EPSG:4326")

#Convert Troms and Finnmark to WGS1984
troms_finnmark_wgs84 <- project(troms_finnmark, "EPSG:4326")

#Convert pres_buff
pres_buff_wgs84 <- project(pres_buff, "EPSG:4326")

#Convert presence points to WGS1984
S_dro_sf <- st_as_sf(S_dro, coords = c("X", "Y"), crs = "EPSG:32633")
S_dro_wgs84 <- st_transform(S_dro_sf, "EPSG:4326")

# Convert the original Troms and Finnmark (if needed)
troms_finnmark_reproj_wgs84 <- project(troms_finnmark_reproj, "EPSG:4326")

Supplementary_Figure_3A <- ggplot() +
  geom_sf(data = st_as_sf(troms_finnmark_wgs84), 
          color = "#b4b4b4", fill = NA, alpha = 0.1) +
  geom_sf(data = st_as_sf(pres_buff_wgs84), color = "blue", fill = NA, linewidth = 0.8) +
  geom_sf(data = st_as_sf(mod_region_counties_wgs84), 
          color = "black", fill = "grey", linewidth = 0.8, alpha = 0.8) +
  geom_sf(data = S_dro_wgs84, 
          color = "red", size = 1, shape = 20) +
  theme_classic() +
  coord_sf(expand = FALSE, xlim = c(17, 27), ylim = c(69, 71)) +
  theme(
    legend.position = c(0.2, 0.95),
    legend.justification = c("right", "top"),
    legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
    plot.title = element_text(size = 26),
    axis.title = element_text(size = 14)) +
  labs(x = "", y = "Latitude", 
       title = "A")





# Check if multiple points fall in the same cells
cell_numbers <- cellFromXY(env_calib, S_dro[, c("X", "Y")])
length(unique(cell_numbers))
length(cell_numbers) 



# Create gridded data for SDMs
gridded_data <- gridRecords(rst = env_calib, pres.coords = UrchMod[ , c("X", "Y")])

# Check the result
head(gridded_data)
nrow(gridded_data)

# This should be the same number as nrow(gridded_data)
sum(!is.na(values(env_calib[[1]])))

# Creating presence as factor level for RF
gridded_data$presence_fact <- factor(
  x = gridded_data$presence, 
  levels = c(0, 1), 
  labels = c("0", "1"))

# summarising presence / absence
presence_count <- sum(gridded_data$presence == 1)
absence_count <- sum(gridded_data$presence == 0)
total_count <- nrow(gridded_data)

# Print the results
cat("Presence rows:", presence_count, "\n")
cat("Absence rows:", absence_count, "\n")
cat("Total rows:", total_count, "\n")
cat("Presence percentage:", round(presence_count/total_count*100, 2), "%\n")
cat("Absence percentage:", round(absence_count/total_count*100, 2), "%\n")



# create raster stack
layers_cut_stack <- stack(env_calib)
crs(layers_cut_stack) <- crs(env_calib)

# plot the gridded records:
plot(layers_cut_stack[[1]])
points(subset(gridded_data, presence == 0, select = c("x", "y")), col = "red", cex = 0.1) # plot the absences (pixels without presence records)
points(subset(gridded_data, presence == 1, select = c("x", "y")), col = "blue", cex = 0.2) # plot the presences (pixels with presence records)


# testing VIF
vars <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")
vars_sel <- corSelect(data = gridded_data, sp.cols = "presence", var.cols = vars, cor.thresh = 0.7, select = "VIF")
vars_sel <- vars_sel$selected.vars
vars_sel # Y was removed, inflated with X, but we keep it, as X and Y will 'represent' our spatial random effects
vars_sel <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")


# Presence points centroid
pres_centroids <- vect(gridded_data[gridded_data$presence == 1, ], geom = c("x", "y"), crs = "epsg:32633")
plot(pres_centroids)
pres_centroids_spatial <- as(pres_centroids, "Spatial")
plot(pres_centroids_spatial)



# Dividing study area for spatial cross validation
layers_cut_stack_reordered <- layers_cut_stack[[c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")]]

plot(layers_cut_stack_reordered)
# convert 'dat' to a spatial vector map with its coordinate reference system:
names(gridded_data)

# Get the CRS as a character string
crs_string <- as.character(crs(layers_cut_stack_reordered))

dat_points <- vect(gridded_data, geom = c("X", "Y"), crs = crs_string)
par(mfrow = c(1, 1))
plot(dat_points, cex = 0.1)

# convert to sf
dat_sf <- st_as_sf(dat_points)

# set block size
block_size <- 30000  # 30-km blocks

# Create spatial cross-validation folds
blocks <- cv_spatial(
  x = dat_sf,
  column = "presence",
  r = layers_cut_stack_reordered[[1]],
  size = block_size,
  k = 5,
  selection = "random",
  seed = 999)

# Display results
print(blocks)
plot(blocks)

# Check the structure of the blocks object
str(blocks)
# Access fold information correctly
fold_ids <- blocks$folds_list
print("Fold structure:")
str(fold_ids)

# Get training and testing indices for each fold
for(i in 1:5) {
  train_indices <- blocks$folds_list[[i]][[1]]
  test_indices <- blocks$folds_list[[i]][[2]]
  
  cat("Fold", i, ":\n")
  cat("  Training samples:", length(train_indices), "\n")
  cat("  Testing samples:", length(test_indices), "\n\n")
}

# Alternative: Use the records table for summary statistics
print("Summary of fold assignments:")
print(blocks$records)

# Get the fold assignments for each point
fold_assignments <- blocks$folds_ids
print("Fold assignments (first 20):")
print(head(fold_assignments, 20))

# Check the distribution of fold assignments
print("Distribution of fold assignments:")
print(table(fold_assignments))


# Plotting blocks in ggplot
blocks_sf <- blocks$blocks
blocks_sf$fold <- as.factor(blocks_sf$folds)

# Supplementary Figure 3B
Supplementary_Figure_3B <- ggplot() +
  geom_sf(data = st_as_sf(troms_finnmark_wgs84), 
          color = "gray", 
          fill = NA, 
          alpha = 0.3) +
  geom_sf(data = blocks_sf, 
          aes(fill = fold), 
          color = "black", 
          alpha = 0.7) +
  geom_sf(data = S_dro_wgs84, 
          color = "red", 
          size = 1, 
          shape = 20) +
  scale_fill_viridis_d(name = "Fold", 
                       option = "plasma", 
                       alpha = 0.8) +
  theme_classic() +
  coord_sf(expand = FALSE, xlim = c(17, 27), ylim = c(69, 71)) +
  theme(
    legend.position = "right",
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    plot.title = element_text(size = 26),
    axis.title = element_text(size = 14),
    plot.margin = unit(c(0, 0, 0, 0), "cm")) +
  labs(x = "Longitude", 
       y = "Latitude", 
       title = "B")


Supplementary_Figure_3 <- ggarrange(Supplementary_Figure_3A, Supplementary_Figure_3B, nrow = 2, ncol = 1, align = c("hv"))
ggsave("Supplementary_Figure_3_new_new.png", Supplementary_Figure_3, width = 8, height = 8, dpi = 300)


# Running models, predictions, leaving out spatial folds
# Get folds from cv_spatial structure
folds <- 1:5
folds

# variables for SDMs
vars_sel

# set the model formulas for the methods that require them:
glm_form <- as.formula(paste("presence ~", paste(vars_sel, collapse = " + ")))
gam_form <- as.formula(paste("presence ~", paste0("s(", vars_sel, ")", collapse = "+")))  # GAM with smoothing splines ('s')
gbm_form <- glm_form
rf_form_fold <- as.formula(paste("presence_fact ~", paste(vars_sel, collapse = "+")))

for (f in folds) {
  message("modelling outside fold ", f)  # inform of progress
  
  # Get training and testing indices for this fold
  train_indices <- blocks$folds_list[[f]][[1]]  # Training indices
  test_indices <- blocks$folds_list[[f]][[2]]   # Testing indices
  
  # Create training and testing datasets
  dat_train <- gridded_data[train_indices, ]
  dat_test <- gridded_data[test_indices, ]
  
  # Check class distribution in training data
  train_presence_count <- sum(dat_train$presence == 1)
  train_absence_count <- sum(dat_train$presence == 0)
  message("Fold ", f, " - Original training data: ", train_presence_count, " presences, ", train_absence_count, " absences")
  
  # Create presence points for this fold (same approach as original)
  pres_centroids_fold <- vect(dat_train[dat_train$presence == 1, ], geom = c("x", "y"), crs = "epsg:32633")
  pres_centroids_spatial_fold <- as(pres_centroids_fold, "Spatial")
  
  # BIOCLIM (presence-only - no balancing needed)
  bioclim_mod_fold <- bioclim(x = layers_cut_stack[[vars_sel]], p = pres_centroids_spatial_fold)
  bioclim_pred_fold <- predict(layers_cut_stack, bioclim_mod_fold)
  gridded_data[test_indices, paste0("bioclim_fold", f, "_pred")] <- terra::extract(bioclim_pred_fold, gridded_data[test_indices, c("x", "y")])
  
  # DOMAIN (presence-only - no balancing needed)
  domain_mod_fold <- domain(x = layers_cut_stack_reordered, p = pres_centroids_spatial_fold)
  domain_pred_fold <- predict(layers_cut_stack_reordered, domain_mod_fold)
  gridded_data[test_indices, paste0("domain_fold", f, "_pred")] <- terra::extract(domain_pred_fold, gridded_data[test_indices, c("x", "y")])
  
  # PRESENCE-ABSENCE MODELS (GLM, GAM, GBM, Random Forest) - use balanced sampling
  if(train_presence_count > 0 && train_absence_count > 0) {
    # Get presence and absence indices
    pres_indices <- which(dat_train$presence == 1)
    abs_indices <- which(dat_train$presence == 0)
    
    # Sample equal numbers from each class
    n_samples <- min(length(pres_indices), length(abs_indices))
    if(n_samples > 0) {
      balanced_pres_indices <- sample(pres_indices, n_samples)
      balanced_abs_indices <- sample(abs_indices, n_samples)
      balanced_train_indices <- c(balanced_pres_indices, balanced_abs_indices)
      
      # Create balanced training dataset
      dat_train_balanced <- dat_train[balanced_train_indices, ]
      
      # LOGGING: Show balanced sample sizes
      message("Fold ", f, " - Balanced training data: ", n_samples, " presences, ", n_samples, " absences")
      
      # GLM (presence-absence - use balanced sampling)
      glm_mod_fold <- glm(formula = glm_form, family = binomial, data = dat_train_balanced)
      gridded_data[test_indices, paste0("glm_fold", f, "_pred")] <- predict(glm_mod_fold, gridded_data[test_indices, ], type = "response")
      message("Fold ", f, " - GLM trained with balanced data")
      
      # GAM (presence-absence - use balanced sampling)
      gam_mod_fold <- gam(formula = gam_form, family = binomial, data = dat_train_balanced)
      gridded_data[test_indices, paste0("gam_fold", f, "_pred")] <- predict(gam_mod_fold, gridded_data[test_indices, ], type = "response")
      message("Fold ", f, " - GAM trained with balanced data")
      
      # GBM (presence-absence - use balanced sampling)
      gbm_mod_fold <- gbm(gbm_form, distribution = "bernoulli", data = dat_train_balanced)
      gridded_data[test_indices, paste0("gbm_fold", f, "_pred")] <- predict(gbm_mod_fold, newdata = gridded_data[test_indices, ], type = "response", n.trees = 100)
      message("Fold ", f, " - GBM trained with balanced data")
      
      # RANDOM FOREST (presence-absence - use balanced sampling)
      # Create factor for balanced data
      dat_train_balanced$presence_fact_balanced <- factor(dat_train_balanced$presence, levels = c(0, 1), labels = c("0", "1"))
      
      # Update formula for balanced data
      rf_form_balanced <- as.formula(paste("presence_fact_balanced ~", paste(vars_sel, collapse = "+")))
      
      rf_mod_fold <- randomForest(formula = rf_form_balanced, data = dat_train_balanced, na.action = na.exclude)
      gridded_data[test_indices, paste0("rf_fold", f, "_pred")] <- predict(rf_mod_fold, newdata = gridded_data[test_indices, ], type = "prob")[, "1"]
      message("Fold ", f, " - Random Forest trained with balanced data")
      
    } else {
      message("Warning: No valid samples for presence-absence models in fold ", f)
      gridded_data[test_indices, paste0("glm_fold", f, "_pred")] <- NA
      gridded_data[test_indices, paste0("gam_fold", f, "_pred")] <- NA
      gridded_data[test_indices, paste0("gbm_fold", f, "_pred")] <- NA
      gridded_data[test_indices, paste0("rf_fold", f, "_pred")] <- NA
    }
  } else {
    message("Warning: No presence or absence data for presence-absence models in fold ", f)
    gridded_data[test_indices, paste0("glm_fold", f, "_pred")] <- NA
    gridded_data[test_indices, paste0("gam_fold", f, "_pred")] <- NA
    gridded_data[test_indices, paste0("gbm_fold", f, "_pred")] <- NA
    gridded_data[test_indices, paste0("rf_fold", f, "_pred")] <- NA
  }
  
  # MAXNET (presence-only - no balancing needed)
  if(train_presence_count > 0) {
    maxnet_mod_fold <- maxnet(p = dat_train[, "presence"], data = dat_train[, vars_sel], f = maxnet.formula(dat_train[, "presence"], dat_train[, vars_sel], classes = "lq"))
    gridded_data[test_indices, paste0("maxnet_fold", f, "_pred")] <- predict(maxnet_mod_fold, gridded_data[test_indices, ], type = "cloglog")
    message("Fold ", f, " - MAXNET trained with all available data")
  } else {
    message("Warning: No presence data for MAXNET in fold ", f)
    gridded_data[test_indices, paste0("maxnet_fold", f, "_pred")] <- NA
  }
  
  # Clean up balanced dataset for next iteration
  if(exists("dat_train_balanced")) {
    rm(dat_train_balanced)
  }
  
  gc()
}

# see the new predictions added to the data frame:
head(gridded_data)

# Evaluating models on their validation folds

fold_cols <- grep("_fold", names(gridded_data))
names(gridded_data)[fold_cols]

models <- c("glm", "gam", "maxnet", "gbm", "rf", "bioclim", "domain")
measures <- c("AUC", "TSS", "AUCPRG", "COR")

my_thresh <- "maxTSS"
classif_metrics <- c("CCR", "Sensitivity", "Specificity", "Precision", "Recall", "TSS", "kappa")
pred_cols <- c("bioclim_pred", "domain_pred", "maxnet_pred", "glm_fav", "gam_fav", "gbm_fav", "rf_fav")

# create an empty table to receive the cross-validation results:
crossval <- as.data.frame(matrix(nrow = length(folds), ncol = length(measures) * length(models)))
colnames(crossval) <- c(outer(models, measures, FUN = paste, sep = "_"))
names(crossval)
crossval <- crossval[ , order(names(crossval))]
crossval



# Cross-validation: Balanced vs imbalanced dataset comparison
# Create separate tables for balanced and imbalanced results
crossval_imbalanced <- as.data.frame(matrix(nrow = length(folds), ncol = length(measures) * length(models)))
colnames(crossval_imbalanced) <- c(outer(models, measures, FUN = paste, sep = "_"))
crossval_imbalanced <- crossval_imbalanced[ , order(names(crossval_imbalanced))]

crossval_balanced <- as.data.frame(matrix(nrow = length(folds), ncol = length(measures) * length(models)))
colnames(crossval_balanced) <- c(outer(models, measures, FUN = paste, sep = "_"))
crossval_balanced <- crossval_balanced[ , order(names(crossval_balanced))]



# Imbalanced datasets
for (m in models) {
  for (f in folds) {
    message("evaluating ", m, " on fold ", f, " (IMBALANCED)")
    
    # Get test indices for this fold
    test_indices <- blocks$folds_list[[f]][[2]]
    
    # Get the fold column name
    fold_col <- names(gridded_data)[grep(paste0(m, "_fold", f), names(gridded_data))]
    fold_col <- fold_col[1]  # Take first match if multiple
    
    if(length(fold_col) > 0 && !is.na(fold_col) && !all(is.na(gridded_data[test_indices, fold_col]))) {
      # Get test data for this fold (IMBALANCED - original approach)
      fold_dat <- gridded_data[test_indices, ]
      
      # AUC (IMBALANCED)
      crossval_imbalanced[f, paste(m, "AUC", sep = "_")] <- AUC(obs = fold_dat[, "presence"], 
                                                                pred = fold_dat[, fold_col], 
                                                                simplif = TRUE)
      
      # TSS (IMBALANCED)
      crossval_imbalanced[f, paste(m, "TSS", sep = "_")] <- threshMeasures(obs = fold_dat[, "presence"], 
                                                                           pred = fold_dat[, fold_col], 
                                                                           thresh = my_thresh, 
                                                                           measures = "TSS", 
                                                                           simplif = TRUE, 
                                                                           standardize = FALSE)
      
      # AUC-PRG (IMBALANCED)
      tryCatch({
        scores_vec <- fold_dat[[fold_col]]
        weights_vec <- fold_dat[["presence"]]
        pr_curve <- pr.curve(scores.class0 = scores_vec, 
                             weights.class0 = weights_vec,
                             curve = TRUE)
        crossval_imbalanced[f, paste(m, "AUCPRG", sep = "_")] <- pr_curve$auc.integral
      }, error = function(e) {
        crossval_imbalanced[f, paste(m, "AUCPRG", sep = "_")] <- NA
        message("AUCPRG error for ", m, " fold ", f, " (imbalanced): ", e$message)
      })
      
      # COR (IMBALANCED)
      crossval_imbalanced[f, paste(m, "COR", sep = "_")] <- cor(fold_dat[, "presence"], 
                                                                fold_dat[, fold_col], 
                                                                use = "complete.obs")
    }
  }
}



# Balanced datasets
for (m in models) {
  for (f in folds) {
    message("evaluating ", m, " on fold ", f, " (BALANCED)")
    
    # Get test indices for this fold
    test_indices <- blocks$folds_list[[f]][[2]]
    
    # Get the fold column name
    fold_col <- names(gridded_data)[grep(paste0(m, "_fold", f), names(gridded_data))]
    fold_col <- fold_col[1]  # Take first match if multiple
    
    if(length(fold_col) > 0 && !is.na(fold_col) && !all(is.na(gridded_data[test_indices, fold_col]))) {
      # Get test data for this fold
      fold_dat <- gridded_data[test_indices, ]
      
      # BALANCE TESTING DATA (same approach as Valavi et al.)
      test_pres_indices <- which(fold_dat$presence == 1)
      test_abs_indices <- which(fold_dat$presence == 0)
      n_test_samples <- min(length(test_pres_indices), length(test_abs_indices))
      
      if(n_test_samples > 0) {
        balanced_test_indices <- c(sample(test_pres_indices, n_test_samples),
                                   sample(test_abs_indices, n_test_samples))
        fold_dat_balanced <- fold_dat[balanced_test_indices, ]
        
        # AUC (BALANCED)
        crossval_balanced[f, paste(m, "AUC", sep = "_")] <- AUC(obs = fold_dat_balanced[, "presence"], 
                                                                pred = fold_dat_balanced[, fold_col], 
                                                                simplif = TRUE)
        
        # TSS (BALANCED)
        crossval_balanced[f, paste(m, "TSS", sep = "_")] <- threshMeasures(obs = fold_dat_balanced[, "presence"], 
                                                                           pred = fold_dat_balanced[, fold_col], 
                                                                           thresh = my_thresh, 
                                                                           measures = "TSS", 
                                                                           simplif = TRUE, 
                                                                           standardize = FALSE)
        
        # AUC-PRG (BALANCED)
        tryCatch({
          scores_vec <- fold_dat_balanced[[fold_col]]
          weights_vec <- fold_dat_balanced[["presence"]]
          pr_curve_balanced <- pr.curve(scores.class0 = scores_vec, 
                                        weights.class0 = weights_vec,
                                        curve = TRUE)
          crossval_balanced[f, paste(m, "AUCPRG", sep = "_")] <- pr_curve_balanced$auc.integral
        }, error = function(e) {
          crossval_balanced[f, paste(m, "AUCPRG", sep = "_")] <- NA
          message("AUCPRG error for ", m, " fold ", f, " (balanced): ", e$message)
        })
        
        # COR (BALANCED)
        crossval_balanced[f, paste(m, "COR", sep = "_")] <- cor(fold_dat_balanced[, "presence"], 
                                                                fold_dat_balanced[, fold_col], 
                                                                use = "complete.obs")
        
        message("Fold ", f, " - Balanced test data: ", n_test_samples, " presences, ", n_test_samples, " absences")
      } else {
        # If can't balance, set to NA
        crossval_balanced[f, paste(m, "AUC", sep = "_")] <- NA
        crossval_balanced[f, paste(m, "TSS", sep = "_")] <- NA
        crossval_balanced[f, paste(m, "AUCPRG", sep = "_")] <- NA
        crossval_balanced[f, paste(m, "COR", sep = "_")] <- NA
      }
    }
  }
}


# Add diagnostic checks before correlation
fold_dat_balanced_check <- fold_dat_balanced[, c("presence", fold_col)]
names(fold_dat_balanced_check) <- c("presence", "prediction")

# Remove any rows with NAs
fold_dat_balanced_check <- fold_dat_balanced_check[complete.cases(fold_dat_balanced_check), ]

# Check data ranges
cat("\n=== DIAGNOSTIC FOR FOLD", f, "MODEL", m, "===\n")
cat("Presence range:", range(fold_dat_balanced_check$presence), "\n")
cat("Prediction range:", range(fold_dat_balanced_check$prediction), "\n")
cat("Number of observations:", nrow(fold_dat_balanced_check), "\n")
cat("Presence values:", unique(fold_dat_balanced_check$presence), "\n")

# Calculate correlation with explicit method
cor_value <- cor(fold_dat_balanced_check$presence, 
                 fold_dat_balanced_check$prediction, 
                 method = "pearson",
                 use = "complete.obs")

cat("Correlation value:", cor_value, "\n")
cat("Is correlation > 1?", cor_value > 1, "\n")

crossval_balanced[f, paste(m, "COR", sep = "_")] <- cor_value


# Comparison visualisation
# Boxplot
par(mfrow = c(1, 2), mar = c(7, 3, 2, 1))

# Imbalanced test data boxplot
boxplot(crossval_imbalanced, col = rep(1:length(models), each = length(measures)), 
        las = 2, cex.axis = 0.8, main = "Imbalanced Test Data (Original)")
abline(h = 1)    # Perfect performance
abline(h = 0.7, col = "darkred", lty = 2)
abline(h = 0.5, col = "orange", lty = 2)
abline(h = 0, col = "black", lty = 2)
abline(h = 0.4, col = "darkblue", lty = 2)

# Balanced test data boxplot
boxplot(crossval_balanced, col = rep(1:length(models), each = length(measures)), 
        las = 2, cex.axis = 0.8, main = "Balanced Test Data")
abline(h = 1)    # Perfect performance
abline(h = 0.7, col = "darkred", lty = 2)
abline(h = 0.5, col = "orange", lty = 2)
abline(h = 0, col = "black", lty = 2)
abline(h = 0.4, col = "darkblue", lty = 2)

par(mfrow = c(1, 1))

# Performance comparison
print("Imbalanced versus balanced")

# Calculate means for each approach
imbalanced_means <- sapply(crossval_imbalanced, mean, na.rm = TRUE)
balanced_means <- sapply(crossval_balanced, mean, na.rm = TRUE)

# Extract Model and Metric from the names properly
mean_names <- names(imbalanced_means)
# Split by underscore - last part is metric, first part(s) is model
name_parts <- strsplit(mean_names, "_")
# Get the metric (last part)
extracted_metrics <- sapply(name_parts, function(x) x[length(x)])
# Get the model (everything except last part, joined back)
extracted_models <- sapply(name_parts, function(x) paste(x[-length(x)], collapse = "_"))

# Create comparison table with proper matching
comparison_table <- data.frame(
  Model = extracted_models,
  Metric = extracted_metrics,
  Imbalanced_Mean = imbalanced_means,
  Balanced_Mean = balanced_means,
  Difference = balanced_means - imbalanced_means,
  Improvement_Percent = ((balanced_means - imbalanced_means) / imbalanced_means) * 100,
  stringsAsFactors = FALSE
)

print(comparison_table)

# 3. Supplementary Figure 7
png("Supplementary_Figure_7_new_new_XY.png", width = 10, height = 10, units = "in", res = 300)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 3), oma = c(1.5, 1.5, 0, 0))

# Plot 1: AUC comparison
auc_data <- comparison_table[comparison_table$Metric == "AUC", ]
auc_data_valid <- auc_data[complete.cases(auc_data[, c("Imbalanced_Mean", "Balanced_Mean")]), ]
if(nrow(auc_data_valid) > 0) {
  plot(auc_data_valid$Imbalanced_Mean, auc_data_valid$Balanced_Mean, 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", pch = 16, col = "blue",
       xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)  # Increased font sizes
  abline(0, 1, col = "red", lty = 2)  # Perfect correlation line
  text(auc_data_valid$Imbalanced_Mean, auc_data_valid$Balanced_Mean, auc_data_valid$Model, pos = 3, cex = 1)
} else {
  plot(0.5, 0.5, type = "n", 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)
  abline(0, 1, col = "red", lty = 2)
  text(0.5, 0.5, "No valid data", col = "gray")
}
text(0.5, 0.95, "AUC-ROC", cex = 1.2)  # Title inside plot

# Plot 2: TSS comparison
tss_data <- comparison_table[comparison_table$Metric == "TSS", ]
tss_data_valid <- tss_data[complete.cases(tss_data[, c("Imbalanced_Mean", "Balanced_Mean")]), ]
if(nrow(tss_data_valid) > 0) {
  plot(tss_data_valid$Imbalanced_Mean, tss_data_valid$Balanced_Mean, 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", pch = 16, col = "green",
       xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)  # Increased font sizes
  abline(0, 1, col = "red", lty = 2)  # Perfect correlation line
  text(tss_data_valid$Imbalanced_Mean, tss_data_valid$Balanced_Mean, tss_data_valid$Model, pos = 3, cex = 1)
} else {
  plot(0.5, 0.5, type = "n", 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)
  abline(0, 1, col = "red", lty = 2)
  text(0.5, 0.5, "No valid data", col = "gray")
}
text(0.5, 0.95, "TSS", cex = 1.2)  # Title inside plot

# Plot 3: AUC-PRG comparison
aucprg_data <- comparison_table[comparison_table$Metric == "AUCPRG", ]
aucprg_data_valid <- aucprg_data[complete.cases(aucprg_data[, c("Imbalanced_Mean", "Balanced_Mean")]), ]
if(nrow(aucprg_data_valid) > 0) {
  plot(aucprg_data_valid$Imbalanced_Mean, aucprg_data_valid$Balanced_Mean, 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", pch = 16, col = "purple",
       xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)  # Increased font sizes
  abline(0, 1, col = "red", lty = 2)  # Perfect correlation line
  text(aucprg_data_valid$Imbalanced_Mean, aucprg_data_valid$Balanced_Mean, aucprg_data_valid$Model, pos = 3, cex = 1)
} else {
  plot(0.5, 0.5, type = "n", 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)
  abline(0, 1, col = "red", lty = 2)
  text(0.5, 0.5, "No valid data", col = "gray")
}
text(0.5, 0.95, "AUC-PRG", cex = 1.2)  # Title inside plot

# Plot 4: COR comparison
cor_data <- comparison_table[comparison_table$Metric == "COR", ]
cor_data_valid <- cor_data[complete.cases(cor_data[, c("Imbalanced_Mean", "Balanced_Mean")]), ]
if(nrow(cor_data_valid) > 0) {
  plot(cor_data_valid$Imbalanced_Mean, cor_data_valid$Balanced_Mean, 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", pch = 16, col = "orange",
       xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)  # Increased font sizes
  abline(0, 1, col = "red", lty = 2)  # Perfect correlation line
  text(cor_data_valid$Imbalanced_Mean, cor_data_valid$Balanced_Mean, cor_data_valid$Model, pos = 3, cex = 1)
} else {
  plot(0.5, 0.5, type = "n", 
       xlab = "Imbalanced Test Data", ylab = "Down-sampled Test Data",
       main = "", xlim = c(0, 1), ylim = c(0, 1),
       cex.axis = 1.2, cex.lab = 1.3)
  abline(0, 1, col = "red", lty = 2)
  text(0.5, 0.5, "No valid data", col = "gray")
}
text(0.5, 0.95, expression(paste(bold(italic("r")))), cex = 1.2)  # Title inside plot

# Reset plotting parameters
par(mfrow = c(1, 1))
dev.off()


# Summary stats
print("Summary stats:")

for(metric in measures) {
  metric_cols_imbalanced <- grep(paste0("_", metric, "$"), names(crossval_imbalanced))
  metric_cols_balanced <- grep(paste0("_", metric, "$"), names(crossval_balanced))
  
  imbalanced_metric_means <- sapply(crossval_imbalanced[, metric_cols_imbalanced], mean, na.rm = TRUE)
  balanced_metric_means <- sapply(crossval_balanced[, metric_cols_balanced], mean, na.rm = TRUE)
  
  cat("\n", metric, ":\n")
  cat("  Imbalanced test data - Mean:", round(mean(imbalanced_metric_means, na.rm = TRUE), 3), 
      "Range:", round(range(imbalanced_metric_means, na.rm = TRUE), 3), "\n")
  cat("  Balanced test data - Mean:", round(mean(balanced_metric_means, na.rm = TRUE), 3), 
      "Range:", round(range(balanced_metric_means, na.rm = TRUE), 3), "\n")
  cat("  Difference (Balanced - Imbalanced):", 
      round(mean(balanced_metric_means, na.rm = TRUE) - mean(imbalanced_metric_means, na.rm = TRUE), 3), "\n")
  cat("  Improvement (%):", 
      round(((mean(balanced_metric_means, na.rm = TRUE) - mean(imbalanced_metric_means, na.rm = TRUE)) / 
               mean(imbalanced_metric_means, na.rm = TRUE)) * 100, 2), "%\n")
}





# Create and evaluate ensemble model
# Based on balanced test data results select the best models

# Calculate mean performance for each model across all metrics using BALANCED results
model_performance_balanced <- data.frame(
  Model = models,
  AUC_mean = NA,
  TSS_mean = NA,
  AUCPRG_mean = NA,
  COR_mean = NA,
  Overall_score = NA
)

for(i in 1:length(models)) {
  model <- models[i]
  
  # Calculate means for each metric using BALANCED results
  auc_col <- paste0(model, "_AUC")
  tss_col <- paste0(model, "_TSS")
  aucprg_col <- paste0(model, "_AUCPRG")
  cor_col <- paste0(model, "_COR")
  
  model_performance_balanced$AUC_mean[i] <- mean(crossval_balanced[, auc_col], na.rm = TRUE)
  model_performance_balanced$TSS_mean[i] <- mean(crossval_balanced[, tss_col], na.rm = TRUE)
  model_performance_balanced$AUCPRG_mean[i] <- mean(crossval_balanced[, aucprg_col], na.rm = TRUE)
  model_performance_balanced$COR_mean[i] <- mean(crossval_balanced[, cor_col], na.rm = TRUE)
}

# Calculate overall score (weighted average of metrics)
# Updated weights based on balanced evaluation results
model_performance_balanced$Overall_score <- (
  model_performance_balanced$AUC_mean * 0.25 +
    model_performance_balanced$TSS_mean * 0.25 +
    model_performance_balanced$AUCPRG_mean * 0.25 +  # Increased weight due to high sensitivity
    model_performance_balanced$COR_mean * 0.25
)

# Sort by overall performance
model_performance_balanced <- model_performance_balanced[order(model_performance_balanced$Overall_score, decreasing = TRUE), ]

print("Model performance ranking (Balanced Test Data):")
print(model_performance_balanced)

# Also show imbalanced results for comparison
model_performance_imbalanced <- data.frame(
  Model = models,
  AUC_mean = NA,
  TSS_mean = NA,
  AUCPRG_mean = NA,
  COR_mean = NA,
  Overall_score = NA
)

for(i in 1:length(models)) {
  model <- models[i]
  
  # Calculate means for each metric using IMBALANCED results
  auc_col <- paste0(model, "_AUC")
  tss_col <- paste0(model, "_TSS")
  aucprg_col <- paste0(model, "_AUCPRG")
  cor_col <- paste0(model, "_COR")
  
  model_performance_imbalanced$AUC_mean[i] <- mean(crossval_imbalanced[, auc_col], na.rm = TRUE)
  model_performance_imbalanced$TSS_mean[i] <- mean(crossval_imbalanced[, tss_col], na.rm = TRUE)
  model_performance_imbalanced$AUCPRG_mean[i] <- mean(crossval_imbalanced[, aucprg_col], na.rm = TRUE)
  model_performance_imbalanced$COR_mean[i] <- mean(crossval_imbalanced[, cor_col], na.rm = TRUE)
}

model_performance_imbalanced$Overall_score <- (
  model_performance_imbalanced$AUC_mean * 0.25 +
    model_performance_imbalanced$TSS_mean * 0.25 +
    model_performance_imbalanced$AUCPRG_mean * 0.25 +
    model_performance_imbalanced$COR_mean * 0.25
)

model_performance_imbalanced <- model_performance_imbalanced[order(model_performance_imbalanced$Overall_score, decreasing = TRUE), ]

print("Model performance ranking (Imbalanced Test Data - for comparison):")
print(model_performance_imbalanced)




# Selecting models for ensemble based on Cohen's D
# Initialize effect_size_results list
effect_size_results <- list()

# Calculate Cohen's d for each metric
for(metric in c("AUC", "TSS", "AUCPRG", "COR")) {
  # Initialize data frame to store pairwise comparisons
  pairwise_comparisons <- data.frame(
    Model_A = character(),
    Model_B = character(),
    Mean_A = numeric(),
    Mean_B = numeric(),
    SD_A = numeric(),
    SD_B = numeric(),
    Mean_Diff = numeric(),
    Cohens_d = numeric(),
    Magnitude = character(),
    stringsAsFactors = FALSE
  )
  
  # For each pair of models, calculate Cohen's d
  for(i in 1:(length(models) - 1)) {
    for(j in (i + 1):length(models)) {
      model_a <- models[i]
      model_b <- models[j]
      
      # Get column names for this metric for both models
      col_a <- paste0(model_a, "_", metric)
      col_b <- paste0(model_b, "_", metric)
      
      # Get cross-validation results
      if(col_a %in% names(crossval_balanced) && col_b %in% names(crossval_balanced)) {
        values_a <- crossval_balanced[, col_a]
        values_b <- crossval_balanced[, col_b]
      } else if(col_a %in% names(crossval_imbalanced) && col_b %in% names(crossval_imbalanced)) {
        values_a <- crossval_imbalanced[, col_a]
        values_b <- crossval_imbalanced[, col_b]
      } else {
        next
      }
      
      # Remove NAs
      valid_indices <- !is.na(values_a) & !is.na(values_b)
      values_a <- values_a[valid_indices]
      values_b <- values_b[valid_indices]
      
      # Calculate means and standard deviations
      if(length(values_a) > 0 && length(values_b) > 0) {
        mean_a <- mean(values_a, na.rm = TRUE)
        mean_b <- mean(values_b, na.rm = TRUE)
        sd_a <- sd(values_a, na.rm = TRUE)
        sd_b <- sd(values_b, na.rm = TRUE)
        
        # Calculate pooled standard deviation
        pooled_sd <- sqrt((sd_a^2 + sd_b^2) / 2)
        
        # Calculate Cohen's d
        if(pooled_sd > 0) {
          cohens_d <- (mean_a - mean_b) / pooled_sd
        } else {
          cohens_d <- 0  # No difference if no variance
        }
        
        # Classify effect size magnitude
        if(abs(cohens_d) >= 0.8) {
          magnitude <- "Large"
        } else if(abs(cohens_d) >= 0.5) {
          magnitude <- "Medium"
        } else if(abs(cohens_d) >= 0.2) {
          magnitude <- "Small"
        } else {
          magnitude <- "Negligible"
        }
        
        # Add to results
        pairwise_comparisons <- rbind(pairwise_comparisons, data.frame(
          Model_A = model_a,
          Model_B = model_b,
          Mean_A = mean_a,
          Mean_B = mean_b,
          SD_A = sd_a,
          SD_B = sd_b,
          Mean_Diff = mean_a - mean_b,
          Cohens_d = cohens_d,
          Magnitude = magnitude,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  # Store in list
  effect_size_results[[metric]] <- pairwise_comparisons
  
  # Print summary for this metric
  cat("\n", metric, " - Cohen's d pairwise comparisons:\n")
  cat("Total comparisons:", nrow(pairwise_comparisons), "\n")
  if(nrow(pairwise_comparisons) > 0) {
    cat("Mean |d|:", round(mean(abs(pairwise_comparisons$Cohens_d), na.rm = TRUE), 3), "\n")
  }
}


# Calculate mean effect size for each model
model_effect_summary <- data.frame(
  Model = models,
  AUC_Mean_d = NA,
  TSS_Mean_d = NA,
  AUCPRG_Mean_d = NA,
  COR_Mean_d = NA,
  Overall_Mean_d = NA,
  stringsAsFactors = FALSE
)

# For each model, calculate its mean Cohen's d across all comparisons
for(metric in c("AUC", "TSS", "AUCPRG", "COR")) {
  effect_sizes <- effect_size_results[[metric]]
  
  for(model in models) {
    # Get all comparisons involving this model
    model_comparisons <- effect_sizes[effect_sizes$Model_A == model | effect_sizes$Model_B == model, ]
    
    # Calculate signed Cohen's d from the model's perspective
    # Positive d = model performs better
    # Negative d = model performs worse
    d_values <- numeric(nrow(model_comparisons))
    
    for(i in 1:nrow(model_comparisons)) {
      if(model_comparisons$Model_A[i] == model) {
        # Model is A, so use d as-is
        d_values[i] <- model_comparisons$Cohens_d[i]
      } else {
        # Model is B, so flip sign
        d_values[i] <- -model_comparisons$Cohens_d[i]
      }
    }
    
    # Calculate mean effect size for this model
    mean_d <- mean(d_values, na.rm = TRUE)
    model_effect_summary[model_effect_summary$Model == model, paste0(metric, "_Mean_d")] <- mean_d
  }
}

# Calculate overall mean effect size (equal weights across metrics)
model_effect_summary$Overall_Mean_d <- rowMeans(
  model_effect_summary[, c("AUC_Mean_d", "TSS_Mean_d", "AUCPRG_Mean_d", "COR_Mean_d")],
  na.rm = TRUE
)

# Sort by overall mean effect size
model_effect_summary <- model_effect_summary[order(model_effect_summary$Overall_Mean_d, decreasing = TRUE), ]

print("\nModel ranking by mean effect size (Cohen's d):")
print(model_effect_summary)



# Supplementary Figure 8
png("Supplementary_Figure_8_new_new.png", width = 12, height = 10, units = "in", res = 300)

par(mfrow = c(2, 2), mar = c(5, 5, 3, 2))

for(metric in c("AUC", "TSS", "AUCPRG", "COR")) {
  effect_sizes <- effect_size_results[[metric]]
  
  # Create effect size matrix
  n_models <- length(models)
  effect_matrix <- matrix(0, nrow = n_models, ncol = n_models)
  rownames(effect_matrix) <- colnames(effect_matrix) <- models
  
  for(i in 1:nrow(effect_sizes)) {
    model_a <- effect_sizes$Model_A[i]
    model_b <- effect_sizes$Model_B[i]
    d <- effect_sizes$Cohens_d[i]
    
    effect_matrix[model_a, model_b] <- d
    effect_matrix[model_b, model_a] <- -d  # Symmetric with opposite sign
  }
  
  # Order models: top-to-bottom (rows) and left-to-right (cols) as specified
  models_ordered <- c("gam", "glm", "bioclim", "maxnet", "gbm", "rf", "domain")
  models_ordered <- c(intersect(models_ordered, models), setdiff(models, models_ordered))
  effect_matrix <- effect_matrix[models_ordered, models_ordered]
  
  # Keep only lower triangle (set upper triangle and diagonal to NA)
  effect_matrix[upper.tri(effect_matrix, diag = TRUE)] <- NA
  
  # Create color scale (red = negative effect, blue = positive effect)
  colors <- colorRampPalette(c("darkred", "lightcoral", "white", "lightblue", "darkblue"))(100)
  
  # Determine range for consistent scaling (using only non-NA values)
  max_abs_d <- max(abs(effect_matrix), na.rm = TRUE)
  breaks <- seq(-max_abs_d, max_abs_d, length.out = 101)
  
  # Create custom titles for each metric
  if(metric == "AUC") {
    title_text <- bquote("AUC-ROC - Effect Sizes (Cohen's" ~ italic(d) ~ ")")
  } else if(metric == "AUCPRG") {
    title_text <- bquote("AUC-PRG - Effect Sizes (Cohen's" ~ italic(d) ~ ")")
  } else if(metric == "COR") {
    title_text <- bquote(italic(r) ~ "- Effect Sizes (Cohen's" ~ italic(d) ~ ")")
  } else {
    title_text <- bquote(.(metric) ~ "- Effect Sizes (Cohen's" ~ italic(d) ~ ")")
  }
  
  image(1:ncol(effect_matrix), 1:nrow(effect_matrix), t(effect_matrix),
        col = colors, breaks = breaks,
        xlab = "", ylab = "", axes = FALSE,
        main = title_text)
  
  axis(1, at = 1:ncol(effect_matrix), labels = colnames(effect_matrix), las = 2, cex.axis = 1.25)
  axis(2, at = 1:nrow(effect_matrix), labels = rownames(effect_matrix), las = 2, cex.axis = 1.25)
  
  # Add Cohen's d values in each cell (only for lower triangle)
  for(i in 1:nrow(effect_matrix)) {
    for(j in 1:ncol(effect_matrix)) {
      if(!is.na(effect_matrix[i, j])) {  # Only plot non-NA values
        d_value <- effect_matrix[i, j]
        # Use white text for dark backgrounds, black for light backgrounds
        text_color <- ifelse(abs(d_value) > max_abs_d * 0.5, "white", "black")
        text(j, i, round(d_value, 2), cex = 1, col = text_color)
      }
    }
  }
}

par(mfrow = c(1, 1))
# Close PNG device
dev.off()


# Final model training (balanced approach)
pres_indices <- which(gridded_data$presence == 1)
abs_indices <- which(gridded_data$presence == 0)
n_samples <- min(length(pres_indices), length(abs_indices))

if(n_samples > 0) {
  balanced_pres_indices <- sample(pres_indices, n_samples)
  balanced_abs_indices <- sample(abs_indices, n_samples)
  balanced_train_indices <- c(balanced_pres_indices, balanced_abs_indices)
  gridded_data_balanced <- gridded_data[balanced_train_indices, ]
  
  print(paste("Balanced training data:", n_samples, "presences,", n_samples, "absences"))
} else {
  gridded_data_balanced <- gridded_data
  print("Using all available data (unbalanced)")
}

# Set up model formulas
glm_form <- as.formula(paste("presence ~", paste(vars_sel, collapse = " + ")))
gam_form <- as.formula(paste("presence ~", paste0("s(", vars_sel, ")", collapse = "+")))
gbm_form <- glm_form
rf_form <- as.formula(paste("presence_fact ~", paste(vars_sel, collapse = "+")))

# Train individual models on balanced data only
print("Training GLM...")
glm_mod_final <- glm(formula = glm_form, family = binomial, data = gridded_data_balanced)

print("Training GAM...")
gam_mod_final <- gam(formula = gam_form, family = binomial, data = gridded_data_balanced)

print("Training GBM...")
gbm_mod_final <- gbm(gbm_form, distribution = "bernoulli", data = gridded_data_balanced, 
                     n.trees = 100, verbose = FALSE)

print("Training Random Forest...")
rf_mod_final <- randomForest(formula = rf_form, data = gridded_data_balanced, 
                             na.action = na.exclude, importance = TRUE)

print("Training MAXNET...")
maxnet_mod_final <- maxnet(p = gridded_data_balanced$presence, 
                           data = gridded_data_balanced[, vars_sel], 
                           f = maxnet.formula(gridded_data_balanced$presence, 
                                              gridded_data_balanced[, vars_sel], 
                                              classes = "lq"))

print("Training BIOCLIM...")
pres_centroids <- vect(gridded_data_balanced[gridded_data_balanced$presence == 1, ], 
                       geom = c("x", "y"), crs = "epsg:32633")
pres_centroids_spatial <- as(pres_centroids, "Spatial")
bioclim_mod_final <- bioclim(x = layers_cut_stack[[vars_sel]], p = pres_centroids_spatial)

print("Training DOMAIN...")
domain_mod_final <- domain(x = layers_cut_stack_reordered, p = pres_centroids_spatial)



# Create ensemble predictions
# Make predictions with each model on training area
glm_pred_training <- predict(glm_mod_final, gridded_data, type = "response")
gam_pred_training <- predict(gam_mod_final, gridded_data, type = "response")
gbm_pred_training <- predict(gbm_mod_final, gridded_data, type = "response", n.trees = 100)
rf_pred_training <- predict(rf_mod_final, gridded_data, type = "prob")[, "1"]
maxnet_pred_training <- predict(maxnet_mod_final, gridded_data, type = "cloglog")
bioclim_pred_training <- terra::extract(predict(layers_cut_stack, bioclim_mod_final), gridded_data[, c("x", "y")])
domain_pred_training <- terra::extract(predict(layers_cut_stack_reordered, domain_mod_final), gridded_data[, c("x", "y")])

# Rescale all predictions to 0-1
rescale_predictions <- function(pred) {
  if(all(is.na(pred))) return(pred)
  min_val <- min(pred, na.rm = TRUE)
  max_val <- max(pred, na.rm = TRUE)
  if(max_val > min_val) {
    return((pred - min_val) / (max_val - min_val))
  } else {
    return(pred)
  }
}

glm_pred_rescaled <- rescale_predictions(glm_pred_training)
gam_pred_rescaled <- rescale_predictions(gam_pred_training)
gbm_pred_rescaled <- rescale_predictions(gbm_pred_training)
rf_pred_rescaled <- rescale_predictions(rf_pred_training)
maxnet_pred_rescaled <- rescale_predictions(maxnet_pred_training)
bioclim_pred_rescaled <- rescale_predictions(bioclim_pred_training)
domain_pred_rescaled <- rescale_predictions(domain_pred_training)


# Create matrix with all model predictions

all_predictions <- data.frame(
  DOMAIN = domain_pred_rescaled,
  RF = rf_pred_rescaled,
  GBM = gbm_pred_rescaled,
  MaxNet = maxnet_pred_rescaled,
  BIOCLIM = bioclim_pred_rescaled,
  GLM = glm_pred_rescaled,
  GAM = gam_pred_rescaled
)

# Calculate correlation matrix
correlation_matrix_all <- cor(all_predictions, use = "complete.obs")

print(round(correlation_matrix_all, 3))
print(colnames(correlation_matrix_all))


# Supplementary Figure 9
# Selected models for ensemble
selected_models <- c("DOMAIN", "RF")

png("Supplementary_Figure_9_new_new.png", width = 12, height = 10, units = "in", res = 300)
par(mar = c(8, 8, 4, 2))

# Color palette - diverging scale: red for negative, blue for positive
colors <- colorRampPalette(c("darkred", "red", "lightcoral", "white", "lightblue", "blue", "darkblue"))(100)

# Determine the actual range of correlation values
cor_range <- range(correlation_matrix_all, na.rm = TRUE)
max_abs_cor <- max(abs(cor_range))

# Create image with symmetric breaks centered at 0
image(1:ncol(correlation_matrix_all), 1:nrow(correlation_matrix_all), 
      t(correlation_matrix_all),
      col = colors,
      breaks = seq(-max_abs_cor, max_abs_cor, length.out = 101),
      xlab = "", ylab = "", axes = FALSE,
      main = "Model Prediction Correlation Matrix")

# Add axes - draw labels individually to allow different fonts
model_names <- colnames(correlation_matrix_all)

# X-axis labels (bottom)
for(i in 1:length(model_names)) {
  is_selected <- model_names[i] %in% selected_models
  axis(1, at = i, labels = model_names[i], 
       las = 2, 
       font = ifelse(is_selected, 2, 1),
       cex.axis = ifelse(is_selected, 1.2, 1.0),
       tick = FALSE)
}
# Add tick marks separately
axis(1, at = 1:length(model_names), labels = FALSE)

# Y-axis labels (left)
for(i in 1:length(model_names)) {
  is_selected <- model_names[i] %in% selected_models
  axis(2, at = i, labels = model_names[i], 
       las = 2, 
       font = ifelse(is_selected, 2, 1),
       cex.axis = ifelse(is_selected, 1.2, 1.0),
       tick = FALSE)
}
# Add tick marks separately
axis(2, at = 1:length(model_names), labels = FALSE)

# Add correlation values with dynamic text color based on correlation strength
for(i in 1:nrow(correlation_matrix_all)) {
  for(j in 1:ncol(correlation_matrix_all)) {
    # Determine if this cell involves selected models
    is_selected <- (rownames(correlation_matrix_all)[i] %in% selected_models) & 
      (colnames(correlation_matrix_all)[j] %in% selected_models)
    
    cor_value <- correlation_matrix_all[i, j]
    
    # Determine text color: white for |correlation| > 0.5, black otherwise
    abs_cor <- abs(cor_value)
    text_color <- ifelse(abs_cor > 0.5, "white", "black")
    
    text(j, i, round(cor_value, 2), 
         col = text_color,
         cex = ifelse(is_selected, 1.3, 1.0),
         font = ifelse(is_selected, 2, 1))
  }
}

# Add boxes around selected models
selected_indices <- which(colnames(correlation_matrix_all) %in% selected_models)
for(idx in selected_indices) {
  rect(idx - 0.5, 0.5, idx + 0.5, nrow(correlation_matrix_all) + 0.5, 
       border = "black", lwd = 3)
  rect(0.5, idx - 0.5, ncol(correlation_matrix_all) + 0.5, idx + 0.5, 
       border = "black", lwd = 3)
}

par(mar = c(5, 4, 4, 2))
dev.off()


# Creating ensemble prediction with 
ensemble_pred_training <- rowMeans(cbind(
  domain_pred_rescaled,
  rf_pred_rescaled),
  na.rm = TRUE)

# Add ensemble predictions to gridded_data
gridded_data$ensemble_pred_training <- ensemble_pred_training


# Project to entire study area
layers_full_stack <- stack(env)
layers_full_stack_reordered <- layers_full_stack[[names(layers_cut_stack_reordered)]]

# Make predictions on full study area
print("Projecting GLM...")
glm_pred_full <- predict(layers_full_stack, glm_mod_final, type = "response")

print("Projecting GAM...")
gam_pred_full <- predict(layers_full_stack, gam_mod_final, type = "response")

print("Projecting GBM...")
gbm_pred_full <- predict(layers_full_stack, gbm_mod_final, type = "response", n.trees = 100)

print("Projecting Random Forest...")
rf_pred_full <- predict(layers_full_stack, rf_mod_final, type = "prob")
rf_pred_full_presence <- rf_pred_full[["layer"]]

print("Projecting MAXNET...")
maxnet_pred_full <- predict(layers_full_stack_reordered, maxnet_mod_final, type = "cloglog")

print("Projecting BIOCLIM...")
bioclim_pred_full <- predict(layers_full_stack, bioclim_mod_final)

print("Projecting DOMAIN...")
domain_pred_full <- predict(layers_full_stack_reordered, domain_mod_final)

# Rescale predictions to 0-1
glm_pred_full_rescaled <- rescale_predictions(values(glm_pred_full))
gam_pred_full_rescaled <- rescale_predictions(values(gam_pred_full))
gbm_pred_full_rescaled <- rescale_predictions(values(gbm_pred_full))
rf_pred_full_rescaled <- rescale_predictions(values(rf_pred_full_presence))
maxnet_pred_full_rescaled <- rescale_predictions(values(maxnet_pred_full))
bioclim_pred_full_rescaled <- rescale_predictions(values(bioclim_pred_full))
domain_pred_full_rescaled <- rescale_predictions(values(domain_pred_full))


# Create ensemble prediction for full study area
ensemble_pred_full_values <- rowMeans(cbind(
  domain_pred_full_rescaled,
  rf_pred_full_rescaled
), na.rm = TRUE)

# Create ensemble raster
ensemble_pred_full <- setValues(gbm_pred_full, ensemble_pred_full_values)


# Calculate prevalence
ensemble_prevalence <- sum(gridded_data$presence == 1, na.rm = TRUE) / nrow(gridded_data)

# Convert to favourability
ensemble_fav_training <- Fav(pred = ensemble_pred_training, sample.preval = ensemble_prevalence)
ensemble_fav_full <- Fav(pred = ensemble_pred_full, sample.preval = ensemble_prevalence)




# Create mapping from old names to new names
var_name_mapping <- data.frame(
  OldName = c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y"),
  NewName = c("Depth", "Curvature", "Bed PAR", "Slope", "Wave Exposure", "Current Speed", "X", "Y"),
  stringsAsFactors = FALSE
)

# Function to rename variables in a data frame
rename_variables <- function(df, var_col = "Variable") {
  if(var_col %in% names(df)) {
    for(i in 1:nrow(var_name_mapping)) {
      df[[var_col]][df[[var_col]] == var_name_mapping$OldName[i]] <- var_name_mapping$NewName[i]
    }
  }
  return(df)
}



# Variable importance, RF
rf_importance <- importance(rf_mod_final, type = 1)
rf_importance_df <- data.frame(
  Variable = rownames(rf_importance),
  MeanDecreaseAccuracy = rf_importance[, "MeanDecreaseAccuracy"],
  stringsAsFactors = FALSE
)

# Rename variables
rf_importance_df <- rename_variables(rf_importance_df, "Variable")

rf_importance_df$PercentImportance <- (rf_importance_df$MeanDecreaseAccuracy / sum(rf_importance_df$MeanDecreaseAccuracy)) * 100

rf_importance_df <- rf_importance_df[order(rf_importance_df$MeanDecreaseAccuracy, decreasing = TRUE), ]

rf_importance_df$Variable <- factor(rf_importance_df$Variable, 
                                    levels = rf_importance_df$Variable[order(rf_importance_df$MeanDecreaseAccuracy)])
print(rf_importance_df)


# Calculate correlation-based R-squared
rf_pred_train <- predict(rf_mod_final, gridded_data_balanced, type = "prob")[, "1"]
rf_cor <- cor(gridded_data_balanced$presence, rf_pred_train, use = "complete.obs")
rf_rsq <- rf_cor^2
rf_variance_explained <- rf_rsq * 100

print(paste("RF Variance Explained (R-squared):", round(rf_rsq, 4)))
print(paste("RF Variance Explained (%):", round(rf_variance_explained, 2), "%"))


# Variable importance, DOMAIN (dismo has no built-in importance; use leave-one-out correlation change)
domain_full_pred <- as.vector(raster::extract(
  predict(layers_cut_stack_reordered, domain_mod_final),
  gridded_data[, c("x", "y")]))
domain_importance_loo <- numeric(length(vars_sel))
names(domain_importance_loo) <- vars_sel
for (v in vars_sel) {
  vars_loo <- setdiff(vars_sel, v)
  stack_loo <- layers_cut_stack_reordered[[vars_loo]]
  domain_loo <- domain(x = stack_loo, p = pres_centroids_spatial)
  pred_loo <- as.vector(raster::extract(
    predict(stack_loo, domain_loo),
    gridded_data[, c("x", "y")]))
  r <- cor(domain_full_pred, pred_loo, use = "complete.obs")
  if (!is.finite(r)) r <- 0
  domain_importance_loo[v] <- 1 - r
}

domain_importance_loo <- pmax(0, domain_importance_loo)
# Build from vars_sel and values in same order (names can be lost after pmax in some R versions)
domain_importance_df <- data.frame(
  Variable = vars_sel,
  Importance = as.numeric(domain_importance_loo),
  stringsAsFactors = FALSE
)
domain_importance_df$PercentImportance <- 100 * domain_importance_df$Importance / sum(domain_importance_df$Importance)
domain_importance_df <- rename_variables(domain_importance_df, "Variable")
domain_importance_df <- domain_importance_df[order(domain_importance_df$Importance, decreasing = TRUE), ]
domain_importance_df$Variable <- factor(domain_importance_df$Variable,
                                        levels = domain_importance_df$Variable[order(domain_importance_df$Importance)])
print("DOMAIN variable importance (leave-one-out; % change in prediction pattern):")
print(domain_importance_df)



# Supplementary Figure 10: variable importance for DOMAIN and RF
comparison_domain_rf <- merge(
  domain_importance_df[, c("Variable", "PercentImportance")],
  rf_importance_df[, c("Variable", "PercentImportance")],
  by = "Variable", suffixes = c("_DOMAIN", "_RF"), all = TRUE
)
comparison_domain_rf[is.na(comparison_domain_rf)] <- 0
axis_limit <- ceiling(max(c(comparison_domain_rf$PercentImportance_DOMAIN, comparison_domain_rf$PercentImportance_RF), na.rm = TRUE) / 5) * 5


# Panel A: DOMAIN
p_domain <- ggplot(domain_importance_df, aes(x = PercentImportance, y = Variable)) +
  geom_col(fill = "steelblue", width = 0.7) +
  labs(x = "Percent Importance (%)", y = "", title = "DOMAIN") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)))

# Panel B: RF
p_rf <- ggplot(rf_importance_df, aes(x = PercentImportance, y = Variable)) +
  geom_col(fill = "darkgreen", width = 0.7) +
  labs(x = "Percent Importance (%)", y = "", title = "Random Forest") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05)))

# Panel C: Scatter – DOMAIN vs RF
p_scatter <- ggplot(comparison_domain_rf, aes(x = PercentImportance_DOMAIN, y = PercentImportance_RF)) +
  geom_point(size = 2, color = "steelblue", alpha = 0.7) +
  geom_text(aes(label = Variable, x = PercentImportance_DOMAIN, y = PercentImportance_RF),
            vjust = -0.5, size = 5, inherit.aes = FALSE) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", linewidth = 0.5) +
  labs(x = "DOMAIN Importance (%)", y = "RF Importance (%)") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 12, face = "plain", hjust = 0, margin = unit(c(0, 0, 5, 0), "pt")),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
    plot.margin = unit(c(5, 5, 5, 5), "pt")
  ) +
  scale_x_continuous(limits = c(0, axis_limit), expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(limits = c(0, axis_limit), expand = expansion(mult = c(0.05, 0.05)))

# Combined figure: top row A + B (DOMAIN and RF), bottom row C (scatter)
top_row <- ggarrange(p_domain, p_rf,
                     ncol = 2, nrow = 1,
                     widths = c(1, 1),
                     labels = c("A", "B"),
                     font.label = list(size = 16, face = "plain"),
                     label.x = 0.1)
Supplementary_Figure_10 <- ggarrange(top_row, p_scatter,
                                     ncol = 1, nrow = 2,
                                     heights = c(1, 1),
                                     labels = c("", "C"),
                                     font.label = list(size = 16, face = "plain"),
                                     label.x = 0.05)

ggsave("Supplementary_Figure_10_new_new.png", plot = Supplementary_Figure_10, width = 14, height = 8, dpi = 300)




# MESS analysis
# remove X and Y from MESS analysis (not needed for environmental comparison)
mess_training <- layers_cut_stack_reordered[[1:6]]
mess_projection <- layers_full_stack_reordered[[1:6]]

# reference data
presence_coords <- gridded_data[gridded_data$presence == 1, c("x", "y")]
reference_values <- terra::extract(mess_training, presence_coords)
reference_values <- na.omit(reference_values)

print(paste("Reference points:", nrow(reference_values)))

# raster stack
print("Layer order check:")
print(paste("Training layers:", paste(names(mess_training), collapse = ", ")))
print(paste("Projection layers:", paste(names(mess_projection), collapse = ", ")))


# MESS for training area (baseline)
mess_training <- mess(x = mess_training, v = reference_values, full = TRUE)
# MESS for projection area
mess_projection <- mess(x = mess_projection, v = reference_values, full = TRUE)



# Convert mess raster-layer part of the RasterBrick to SpatRaster
rmess_training_sr   <- rast(mess_training[["rmess"]])
rmess_projection_sr <- rast(mess_projection[["rmess"]])

ensemble_pred_full_sr <- rast(ensemble_pred_full)
ensemble_fav_full_sr <- rast(ensemble_fav_full)


# MESS analysis results
valid_cells <- !is.na(ensemble_pred_full_sr)

# MESS value ranges
training_mess_range <- range(values(mess_training[["rmess"]]), na.rm = TRUE)
projection_mess_range <- range(values(mess_projection[["rmess"]]), na.rm = TRUE)

print(paste("Training area MESS range:", 
            round(training_mess_range[1], 2), "to", round(training_mess_range[2], 2)))
print(paste("Projection area MESS range:", 
            round(projection_mess_range[1], 2), "to", round(projection_mess_range[2], 2)))

low_similarity_raw <- rmess_projection_sr < 0
low_similarity <- ifel(valid_cells, low_similarity_raw, NA)

high_similarity_raw <- rmess_projection_sr >= 0
high_similarity <- ifel(valid_cells, high_similarity_raw, NA)

# shared denominator: cells where the ensemble has data
total_cells <- sum(values(valid_cells), na.rm = TRUE)

low_sim_cells <- sum(values(low_similarity) == 1, na.rm = TRUE)
low_sim_percentage <- (low_sim_cells / total_cells) * 100

high_sim_cells <- sum(values(high_similarity) == 1, na.rm = TRUE)
high_sim_percentage <- (high_sim_cells / total_cells) * 100

print(sprintf("Percentage of projection area with MESS < 0: %.2f %%", low_sim_percentage))
print(sprintf("Percentage of projection area with MESS >= 0: %.2f %%", high_sim_percentage))



# Supplementary Figure 11
rmess_training_sr   <- rast(mess_training[["rmess"]])
rmess_projection_sr <- rast(mess_projection[["rmess"]])

ensemble_pred_full_sr <- rast(ensemble_pred_full)
ensemble_fav_full_sr <- rast(ensemble_fav_full)

# convert coastline to sp
troms_finnmark_sp <- as(troms_finnmark_reproj, "Spatial")

# Create MESS projection subsets
rmess_projection_nonneg <- ifel(rmess_projection_sr >= 0,
                                rmess_projection_sr,
                                NA)

rmess_projection_neg <- ifel(rmess_projection_sr < 0,
                             rmess_projection_sr,
                             NA)

# Helper function to add panel labels (larger size)
label_panel <- function(r, lab, inset_x = 0.05, inset_y = 0.05, ...) {
  e <- ext(r)
  x <- e[1] + inset_x * (e[2] - e[1])
  y <- e[4] - inset_y * (e[4] - e[3])
  text(x, y, lab, font = 2, cex = 1.8, ...)  # Increased from 1.2 to 1.8
}

mess_colors_full <- rainbow(1000)
zero_color_index <- round((0 - (-350)) / (100 - (-350)) * 999) + 1
mess_colors_negative <- mess_colors_full[1:zero_color_index]
mess_colors_positive <- mess_colors_full[zero_color_index:1000]


par(mar = c(2, 2, 1.5, 1),
    oma = c(0.2, 0.2, 0.2, 0.2),
    cex.main = 1.4,
    cex.axis = 1.2,
    cex.lab = 1.2)

# Panel A: Ensemble Probability (range 0-1)
png("Supplementary_Figure_11_Panel_A_Ensemble_Probability_new.png", width = 6, height = 4, units = "in", res = 300)
plot(ensemble_pred_full_sr, 
     main = "Ensemble Probability", 
     col = rev(topo.colors(100)),
     range = c(0,1))
label_panel(ensemble_pred_full_sr, "A")
plot(troms_finnmark_sp, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()

# Panel B: Ensemble Favourability (range 0-1)
png("Supplementary_Figure_11_Panel_B_Ensemble_Favourability_new.png", width = 6, height = 4, units = "in", res = 300)
plot(ensemble_fav_full_sr, 
     main = "Ensemble Favourability", 
     col = viridis(200),
     range = c(0,1))
label_panel(ensemble_fav_full_sr, "B")
plot(troms_finnmark_sp, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()

# Panel C: MESS - Training Area
png("Supplementary_Figure_11_Panel_C_MESS_Training_new.png", width = 6, height = 4, units = "in", res = 300)
plot(rmess_training_sr,
     main  = "MESS - Training Area",
     col = rainbow(1000),
     range = c(-350, 100))
label_panel(rmess_training_sr, "C")
plot(troms_finnmark_reproj, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()

# Panel D: MESS - Projection Area
png("Supplementary_Figure_11_Panel_D_MESS_Projection_new.png", width = 6, height = 4, units = "in", res = 300)
plot(rmess_projection_sr,
     main  = "MESS - Projection Area",
     col = rainbow(1000),
     range = c(-350, 100),
     legend.args = list(text = "MESS", line = 2.5))
label_panel(rmess_projection_sr, "D")
plot(troms_finnmark_reproj, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()

# Panel E: MESS ≥ 0 - Projection Area
# Using colors corresponding to positive values from Panel D
png("Supplementary_Figure_11_Panel_E_MESS_Projection_NonNegative_new.png", width = 6, height = 4, units = "in", res = 300)
plot(rmess_projection_nonneg,
     main = "MESS ≥ 0 - Projection Area",
     col = mess_colors_positive,
     range = c(0, 100),
     legend.args = list(text = "MESS", line = 2.5))
label_panel(rmess_projection_nonneg, "E")
plot(troms_finnmark_reproj, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()

# Panel F: MESS < 0 - Projection Area
# Using colors corresponding to negative values from Panel D
png("Supplementary_Figure_11_Panel_F_MESS_Projection_Negative_new.png", width = 6, height = 4, units = "in", res = 300)
plot(rmess_projection_neg,
     main = "MESS < 0 - Projection Area",
     col = mess_colors_negative,
     range = c(-300, 0),
     legend.args = list(text = "MESS", line = 2.5))
label_panel(rmess_projection_neg, "F")
plot(troms_finnmark_reproj, add = TRUE, border = "#b4b4b4", lwd = 0.6)
dev.off()



# Disaggregate and calculate biomass
ensemble_prob_dis <- disaggregate(ensemble_pred_full, fact = 20, fun = mean,
                                  method = "bilinear", na.rm = TRUE)
ensemble_fav_dis  <- disaggregate(ensemble_fav_full,  fact = 20, fun = mean,
                                  method = "bilinear", na.rm = TRUE)

ensemble_prob_dis_terra <- rast(ensemble_prob_dis)
ensemble_fav_dis_terra  <- rast(ensemble_fav_dis)



# Align surface and crs with density prediction raster
pred_density_m2 <- rast("Lavin_et_al_MEPS_S_droebachiensis_density_RF.tif")
names(pred_density_m2)
names(pred_density_m2) <- c("predicted_density")

pred_density    <- pred_density_m2 * 625

crs(ensemble_prob_dis_terra) <- crs(pred_density)
crs(ensemble_fav_dis_terra)  <- crs(pred_density)

# Resample to density grid
ensemble_prob_resampled <- resample(ensemble_prob_dis_terra, pred_density, method = "bilinear")
ensemble_fav_resampled  <- resample(ensemble_fav_dis_terra,  pred_density, method = "bilinear")

# Mask to prediction footprint 
ensemble_prob_masked <- mask(ensemble_prob_resampled, pred_density)
ensemble_fav_masked  <- mask(ensemble_fav_resampled,  pred_density)



# Full biomass calculation
result_raster_density <- ensemble_fav_masked * pred_density
result_raster_biomass <- result_raster_density * 26.5  # g per urchin

# convert to wgs 84
result_raster_density_wgs <- project(result_raster_density, "EPSG:4326")
result_raster_biomass_wgs <- project(result_raster_biomass, "EPSG:4326")




# County polygons
finnmark <- troms_finnmark_wgs84[troms_finnmark_wgs84$NAME_1 == "Finnmark", ]
troms    <- troms_finnmark_wgs84[troms_finnmark_wgs84$NAME_1 == "Troms", ]

# Crop biomass
biomass_finnmark <- crop(result_raster_biomass_wgs, finnmark)
biomass_troms    <- crop(result_raster_biomass_wgs, troms)

# Summaries
sum_finnmark <- global(biomass_finnmark, "sum", na.rm = TRUE)[1, 1]
sum_troms <- global(biomass_troms, "sum", na.rm = TRUE)[1, 1]
sum_full <- global(result_raster_biomass, "sum", na.rm = TRUE)[1, 1]

tonnes_finnmark <- sum_finnmark / 1e6
tonnes_troms <- sum_troms / 1e6

# counties together
tonnes_finnmark + tonnes_troms

tonnes_full <- sum_full / 1e6


biomass_results <- list(
  tonnes_finnmark = tonnes_finnmark,
  tonnes_troms    = tonnes_troms,
  tonnes_both     = tonnes_finnmark + tonnes_troms,
  summary_text = capture.output({
    cat("ENSEMBLE MODEL BIOMASS RESULTS:\n")
    cat("==============================\n")
    cat("Total biomass in Finnmark:", round(tonnes_finnmark, 2), "tonnes\n")
    cat("Total biomass in Troms:",    round(tonnes_troms,    2), "tonnes\n")
    cat("Total biomass (both counties):", round(tonnes_finnmark + tonnes_troms, 2), "tonnes\n")
  })
)

print(biomass_results)


# biomass per square meter results
result_raster_density_m2 <- ensemble_fav_masked * pred_density_m2
result_raster_biomass_m2 <- result_raster_density_m2 * 26.5  # g per urchin

result_raster_density_m2_wgs <- project(result_raster_density_m2, "EPSG:4326")
result_raster_biomass_m2_wgs <- project(result_raster_biomass_m2, "EPSG:4326")

# summary for biomass per square meter
terra::global(result_raster_biomass_m2_wgs, c("min", "max", "mean"), na.rm = TRUE)

# summary for density per square meter
terra::global(result_raster_density_m2_wgs, c("min", "max", "mean"), na.rm = TRUE)

# summary for biomass per square meter
biomass_m2_summary <- terra::global(result_raster_biomass_m2_wgs, c("min", "max", "mean"), na.rm = TRUE)

# summary for density per square meter
density_m2_summary <- terra::global(result_raster_density_m2_wgs, c("min", "max", "mean"), na.rm = TRUE)

# save both in one .RData file
save(biomass_m2_summary, density_m2_summary, file = "raster_summaries.RData")

# Save layers

# ensemble probability predictions
#writeRaster(ensemble_prob_masked, 
#            filename = "S_droebachiensis_ensemble_probability_full.tif",
#            overwrite = TRUE)

# ensemble favourability predictions
#writeRaster(ensemble_fav_masked, 
#            filename = "S_droebachiensis_ensemble_favourability_full.tif",
#            overwrite = TRUE)

# full biomass final layer
#writeRaster(result_raster_biomass_wgs, 
#            filename = "S_droebachiensis_biomass_full.tif",
#            overwrite = TRUE)

# biomass per square m
writeRaster(result_raster_biomass_m2_wgs,
            filename = "Lavin_et_al_S_droebachiensis_final_biomass_sqm_wgs84.tif",
            overwrite = TRUE)

# density per square m
#writeRaster(result_raster_density_m2_wgs,
#            filename = "S_droebachiensis_final_density_sqm_wgs84.tif",
#            overwrite = TRUE)





# Creating Figure 6
# Load norge_shape_nina.shp, convert to WGS84, and crop to the two inset areas (lon/lat)
norge_shape_nina <- st_read("norge_shape_nina.shp")
norge_shape_wgs <- st_transform(norge_shape_nina, 4326)

# Define inset bounding boxes in WGS84 (lon/lat)
bbox_inset <- st_as_sfc(st_bbox(c(xmin = 18.73, ymin = 69.6, xmax = 19.14, ymax = 69.75)))
st_crs(bbox_inset) <- 4326

bbox_inset_2 <- st_as_sfc(st_bbox(c(xmin = 23.29, ymin = 70.53, xmax = 23.7, ymax = 70.68)))
st_crs(bbox_inset_2) <- 4326

# Crop norge_shape_wgs to the two inset areas (for plotting coastlines in WGS84)
coastline_tromso <- st_crop(norge_shape_wgs, bbox_inset)
coastline_hammerfest <- st_crop(norge_shape_wgs, bbox_inset_2)

# Crop the raster for Tromsø
raster_tromso <- crop(result_raster_biomass_m2_wgs, ext(18.73, 19.14, 69.6, 69.75))
# Crop the raster for Hammerfest
raster_hammerfest <- crop(result_raster_biomass_m2_wgs, ext(23.29, 23.7, 70.53, 70.68))


# Convert rasters to data frames for ggplot
df_tromso <- as.data.frame(raster_tromso, xy = TRUE)
names(df_tromso)[3] <- "biomass"
df_tromso <- df_tromso[!is.na(df_tromso$biomass), ]

df_hammerfest <- as.data.frame(raster_hammerfest, xy = TRUE)
names(df_hammerfest)[3] <- "biomass"
df_hammerfest <- df_hammerfest[!is.na(df_hammerfest$biomass), ]

# Create color palette with light gray at the low end to avoid white-on-white
greens <- brewer.pal(9, "Greens")
col_palette <- colorRampPalette(c("#f0f0f0a8", greens[3:9]))(100)
# Set scale limits
scale_limits <- c(100, 1500)
scale_breaks <- seq(100, 1500, by = 200)

# Create plot for Tromsø
p_tromso <- ggplot() +
  geom_raster(data = df_tromso, aes(x = x, y = y, fill = biomass)) +
  geom_sf(data = coastline_tromso, fill = "#b4b4b4", color = "black", linewidth = 0.3) +
  geom_point(aes(x = 18.94, y = 69.67), color = "black", size = 1.5) +
  annotate("text", x = 18.94, y = 69.67, label = "Tromsø", 
           hjust = 0.5, vjust = -0.5, size = 5) +
  scale_fill_gradientn(
    colours = col_palette,
    limits = scale_limits,
    breaks = scale_breaks,
    labels = scale_breaks,
    na.value = "white",
    guide = guide_colorbar(
      title = expression("Predicted urchin biomass (wet weight, g m"^"-2"*")"),
      title.position = "right",
      title.theme = element_text(angle = 90, size = 9),
      barwidth = 1,
      barheight = 15,
      nbin = 100,
      label.theme = element_text(size = 14, angle = 180, hjust = 0.5)
    )
  ) +
  coord_sf(crs = st_crs(4326), expand = FALSE) +
  scale_x_continuous(labels = function(x) gsub("[°ENSW]", "", format(x, digits = 4))) +
  scale_y_continuous(labels = function(x) gsub("[°ENSW]", "", format(x, digits = 4))) +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18)
    #plot.margin = margin(5, 5, 5, 5)
  )

# Create plot for Hammerfest
p_hammerfest <- ggplot() +
  geom_raster(data = df_hammerfest, aes(x = x, y = y, fill = biomass)) +
  geom_sf(data = coastline_hammerfest, fill = "#b4b4b4", color = "black", linewidth = 0.3) +
  geom_point(aes(x = 23.68, y = 70.66), color = "black", size = 1.5) +
  annotate("text", x = 23.68, y = 70.66, label = "Hammerfest", 
           hjust = 1.1, vjust = 0.5, size = 5) +
  scale_fill_gradientn(
    colours = col_palette,
    limits = scale_limits,
    breaks = scale_breaks,
    labels = scale_breaks,
    na.value = "white",
    guide = guide_colorbar(
      title = expression("Predicted urchin biomass (wet weight, g m"^"-2"*")"),
      title.position = "right",
      title.theme = element_text(angle = -90, size = 16),
      barwidth = 1,
      barheight = 20,
      nbin = 100,
      label.theme = element_text(size = 20, hjust = 0.5)
    )
  ) +
  coord_sf(crs = st_crs(4326), expand = FALSE) +
  scale_x_continuous(labels = function(x) gsub("[°ENSW]", "", format(x, digits = 4))) +
  scale_y_continuous(labels = function(x) gsub("[°ENSW]", "", format(x, digits = 4))) +
  labs(x = "Longitude", y = "") +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    legend.text = element_text(size = 18),
    #plot.margin = margin(5, 5, 5, 5)
  )


# Figure_6
Figure_6 <- p_tromso + p_hammerfest +
  plot_layout(
    ncol = 2,
    widths = c(1, 1),
    guides = "collect")

# Save the combined plot
ggsave("Figure_6_new_new.png", Figure_6, 
       width = 16, height = 8, units = "in", dpi = 300)





# Creating Supplementary Figure 12
# Combine the predicted biomass raster and the environmental variable stack into one object.
env_stack_cropped_final <- rast("Raster_layer_final_Troms_Finnmark_new.tif")
# change name of final_biomass_m2
names(result_raster_biomass_m2) <- c("predicted_biomass_gsqm")

combined_stack <- c(result_raster_biomass_m2 , env_stack_cropped_final)

# Plotting relationship between predicted density and environmental variables
set.seed(42)
# randomly subsample 50.000
sampled_df <- terra::spatSample(combined_stack, 
                                size = 50000, 
                                method = "random", 
                                na.rm = TRUE, 
                                as.df = TRUE)



long_df <- pivot_longer(sampled_df,
                        cols = -predicted_biomass_gsqm, # Pivot all columns except our predicted value
                        names_to = "environmental_variable",
                        values_to = "value")

# 3. Define plotmath labels
var_labels <- c(
  "wspd90" = "Current~Speed~(m*phantom(0)*s^{-1})",
  "bedpar" = "Bed~PAR",
  "slope" = "Slope~(degree)",
  "curv500" = "Curvature",
  "swm" = "Wave~Exposure~(km^{2}*phantom(0)*s^{-1})",
  "DEM25Norge" = "Depth",
  "X" = "X",
  "Y" = "Y"
)

# removing outliers for current speed and slope
# choose your trim level
trim_lo <- 0.001
trim_hi <- 0.999

long_df_trimmed <- long_df %>%
  group_by(environmental_variable) %>%
  mutate(
    lo = if_else(environmental_variable %in% c("wspd90", "slope"),
                 quantile(value, trim_lo, na.rm = TRUE), -Inf),
    hi = if_else(environmental_variable %in% c("wspd90", "slope"),
                 quantile(value, trim_hi, na.rm = TRUE),  Inf)
  ) %>%
  ungroup() %>%
  filter(value >= lo, value <= hi) %>%
  dplyr::select(-lo, -hi)

# save long_df_trimmed as .Rdata object
#save(long_df_trimmed, file = "Supplementary_Figure_12_long_df_trimmed.Rdata")

# load long_df_trimmed
#load("Supplementary_Figure_12_long_df_trimmed.Rdata")
#head(long_df_trimmed)

# extract the predicted value and environmental variable at the location of in-situ sampling points
load("UrchMod_data.RData")
head(UrchMod)

# extract predicted_biomass_gsqm, plus value for each environmental variable from combined_stack, at the location of in-situ sampling points (new_X and new_Y), using the extract function from terra package
in_situ_data <- terra::extract(combined_stack, UrchMod[, c("new_X", "new_Y")])
head(in_situ_data)
in_situ_data <- in_situ_data %>% drop_na()

# Reshape in-situ values to long format for faceting (x = predictor, y = predicted biomass)
in_situ_long <- in_situ_data %>%
  dplyr::select(predicted_biomass_gsqm, any_of(names(var_labels))) %>%
  pivot_longer(
    cols = -predicted_biomass_gsqm,
    names_to = "environmental_variable",
    values_to = "value"
  ) %>%
  drop_na()

# 4. Plot with facet_wrap and custom labeller
Supplementary_Figure_12 <- ggplot(long_df_trimmed, aes(x = value, y = predicted_biomass_gsqm)) +
  geom_point(alpha = 0.2, size = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "ts", k = 4), color = "red", se = TRUE) +
  geom_point(data = in_situ_long,
             aes(x = value, y = predicted_biomass_gsqm),
             color = "red", size = 1, alpha = 0.8, inherit.aes = FALSE) +
  coord_cartesian(ylim = c(0, 1500)) +
  facet_wrap(
    ~ environmental_variable,
    scales = "free_x",
    labeller = as_labeller(var_labels, label_parsed),
    ncol = 2) +
  labs(
    y = expression("Predicted urchin biomass (g m"^-2*")"),
    x = "Variable Value"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 15),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    axis.title = element_text(size = 18),
    strip.text = element_text(size = 15))

ggsave("Supplementary_Figure_12_new_new_new.png", Supplementary_Figure_12, width = 8, height = 10, dpi = 300)

