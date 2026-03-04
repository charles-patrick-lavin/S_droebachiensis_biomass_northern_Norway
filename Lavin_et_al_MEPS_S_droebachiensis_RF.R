# R script for: Predicting the spatial distribution
# and density of kelp-grazing urchin Strongylocentrotus
# droebachiensis to estimate biomass across northern Norway.

# Charles P. Lavin 1*, Hege Gundersen 1, Pernilla Carlsson 2, Camilla W. Fagerli 1
# 1 Norwegian Institute for Water Research (NIVA), 0579 Oslo, Norway
# 2 Norwegian Institute for Water Research (NIVA), 9007 Tromsø, Norway
# * Corresponding author: Charles P. Lavin (charles.lavin@niva.no)	


# Random Forest geo-spatial density models

# Set wd to location of this file
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
getwd()

# Load required packages
library(dplyr)
library(terra)
library(geodata)
library(sdmpredictors)
library(fuzzySim)
library(tidyverse)
library(stringi)
library(sp)
library(sf)
library(leaflet)
library(leafem)
library(viridis)
library(mgcv)
library(MASS)
library(car)
library(corrplot)
library(dynamicSDM)
library(caret)
library(RandomForestsGLS)
library(randomForest)
library(gstat)
library(BRISC)
library(RANN)
library(SpatialML)
library(spdep)
library(dbscan)
library(Metrics)
library(caret)
library(boot)
library(ggplot2)
library(ggpubr)
library(gridExtra)


options(encoding = "UTF-8")
Sys.setlocale("LC_CTYPE", "en_US.UTF-8")


# Load urching mean density data
load("UrchMod_data.RData")
# Calculating mean by unique sampling point raster cells
sampling_points <- data.frame(new_X = UrchMod$new_X, new_Y = UrchMod$new_Y)

# Get unique sampling points
unique_sampling_points <- unique(sampling_points)

# Create a column in UrchMod to store unique point IDs
UrchMod$unique_point <- match(paste(UrchMod$new_X, UrchMod$new_Y), 
                              paste(unique_sampling_points$new_X, unique_sampling_points$new_Y))

UrchMod_annual <- UrchMod %>% group_by(Aar) %>%
  summarise(records = n())


# Calculating average
UrchMod_final_NA <- UrchMod %>%
  group_by(unique_point) %>%
  mutate(mean_Antall = mean(Antall, na.rm = TRUE)) %>%
  ungroup() %>%
  distinct(unique_point, .keep_all = TRUE)

nrow(UrchMod_final_NA)

# remove NA rows
UrchMod_final <- UrchMod_final_NA %>% drop_na()
nrow(UrchMod_final)

#save(UrchMod_final, file = "UrchMod_final_138.RData")

# changing new_X and new_Y to X and Y and new_depth to DEM25Norge
# (must overlap with raster layer names)
names(UrchMod_final)[names(UrchMod_final) == "new_X"] <- "X"
names(UrchMod_final)[names(UrchMod_final) == "new_Y"] <- "Y"
names(UrchMod_final)[names(UrchMod_final) == "new_depth"] <- "DEM25Norge"
names(UrchMod_final)


# log-transform mean antall
UrchMod_final$density_log <- log1p(UrchMod_final$mean_Antall)  # log(1 + density) to handle zeros
#hist(UrchMod_final$density_log)

# Prepare your data
model_data <- UrchMod_final[, c("mean_Antall", "density_log", "DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")]

corr_data <- model_data[, 3:8]
names(corr_data) <- c("Depth", "Curvature", "Bed PAR", "Slope", "Wave Exposure", "Current Speed")

# checking pairwise correlation
cor_matrix <- cor(corr_data, use = "complete.obs")

# Supplementary Figure 2
#png("Supplementary_Figure_2.png", width = 800, height = 800, res = 120)
par(mar = c(5, 4, 4, 2) + 0.5)  # Increase top margin
corrplot(cor_matrix, method = "color", addCoef.col = "black", 
         tl.col = "black", number.cex = 0.7, 
         main = "")
#dev.off()

# use corSelect to examine VIF
vars <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90")
vars_sel <- corSelect (data = model_data , var.cols = vars , cor.thresh = 0.7, select = "VIF")
vars_sel



# RF_GLS
set.seed(123)

# Step 1: Split data into 80% training and 20% remaining
trainIndex <- createDataPartition(model_data$density_log, p = 0.8, list = FALSE)
train_data <- model_data[trainIndex, ]
test_data <- model_data[-trainIndex, ]

# Check dimensions
cat("Training Data:", dim(train_data)[1], "rows\n")
cat("Testing Data:", dim(test_data)[1], "rows\n")

# Extract coordinates
coords <- as.matrix(model_data[, c("X", "Y")])

# Response variable and predictors
y <- model_data$mean_Antall
x <- as.matrix(model_data[, c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90")])


model_data_sf <- st_as_sf(
  model_data, 
  coords = c("X", "Y"), 
  crs = 32633 # UTM Zone 33N for Norway
)

# plot model_data_sf in plet
model_data_vect <- vect(model_data_sf)
plet() |>
  points(model_data_vect, cex = 1, col = "blue", popup = TRUE)

# Plot spatial distribution
ggplot(data = model_data_sf) +
  geom_sf(aes(color = mean_Antall)) +
  scale_color_viridis_c() +
  theme_minimal() +
  labs(title = "Spatial Distribution of Urchin Density", color = "Density")

model_data_sp <- as(model_data_sf, "Spatial")

# Compute the empirical variogram
v <- variogram(mean_Antall ~ 1, data = model_data_sp)
print(v)
plot(v, main = "Adjusted Empirical Variogram")

fit.variogram(v, vgm(1, "Mat"))

f = function(x) attr(m.fit <<- fit.variogram(v, vgm(,"Mat",nugget=NA,kappa=x)),"SSErr")
optimize(f, c(0.1, 5))
plot(v, m.fit)
print(m.fit)

# editing np point label
v_sub <- v[seq(1, nrow(v), by = 2), ]
offset <- 2
v_sub$label_y <- with(v_sub, sqrt(gamma) + rep(c(offset, -offset), length.out = nrow(v_sub)))

Figure_3b <- ggplot(v_sub, aes(x = dist / 1000, y = sqrt(gamma))) +
  geom_point(size = 2, color = "blue") +
  geom_line(data = v, aes(x = dist / 1000, y = sqrt(gamma)), color = "blue", alpha = 0.5) +
  labs(
    x = "Distance (km)",
    y = "",
    title = "B"
  ) +
  geom_text(
    aes(label = paste0("np=", np), y = label_y),
    size = 2.5,
    position = position_nudge(x = 1.25)
  ) +
  scale_x_continuous(breaks = seq(0, max(v$dist, na.rm = TRUE) / 1000, by = 10)) +
  scale_y_continuous(breaks = seq(0, 50, 10), limits = c(0, 50)) +
  theme_classic() +
  theme_classic() +
  theme(
    title = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    panel.border = element_blank(),
    panel.background = element_rect(fill = "white", color = NA)
  )


# creating a variogram within a distance of 25 m
v_cell_size <- variogram(mean_Antall ~ 1, data = model_data_sp, width = 25)
head(v_cell_size, 10)

# plot the variogram within a distance of 25 m
Figure_3a <- ggplot(v_cell_size[1:9,], aes(x = dist, y = sqrt(gamma))) +
  geom_point(size = 2, color = "blue") +
  geom_line(color = "blue", alpha = 0.5) +
  labs(
    x = "Distance (m)",
    y = "Root Semivariance",
    title = "A"
  ) +
  geom_text(
    aes(label = paste0("np=", np)),
    vjust = 2,
    size = 2.5) +
  scale_x_continuous(breaks = seq(0, 225, 25)) +
  scale_y_continuous(breaks = seq(0, 20, 5), limits = c(0, 22)) +
  theme_classic() +
  theme(
    title = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    panel.border = element_blank(),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Figure 3
Figure_3 <- ggarrange(Figure_3a, Figure_3b, ncol = 2, align = "hv")
ggsave("Figure_3_new.png", Figure_3, width = 8, height = 4, dpi = 300, bg = "transparent")




# Automatic parameter estimation
# using RFGLS_spatial
set.seed(123)
est_matern_auto <- RFGLS_estimate_spatial(
  coords, y, x, ntree = 50, cov.model = "matern")

set.seed(123)
est_sph_auto <- RFGLS_estimate_spatial(
  coords, y, x, ntree = 50, cov.model = "spherical")

set.seed(123)
est_gau_auto <- RFGLS_estimate_spatial(
  coords, y, x, ntree = 50, cov.model = "gaussian")

set.seed(123)
est_exp_auto <- RFGLS_estimate_spatial(
  coords, y, x, ntree = 50, cov.model = "exponential")

print(est_matern_auto$parameters)
print(est_exp_auto$parameters)
print(est_sph_auto$parameters)
print(est_gau_auto$parameters)
str(est_matern_auto)
str(est_exp_auto)
str(est_sph_auto)
str(est_gau_auto)


# trying with BRISC
brisc_out_mat <- BRISC_estimation(coords, y, x, cov.model = "matern")
print(brisc_out_mat$Theta)

brisc_out_exp <- BRISC_estimation(coords, y, x, cov.model = "exponential")
print(brisc_out_exp$Theta)

brisc_out_sph <- BRISC_estimation(coords, y, x, cov.model = "spherical")
print(brisc_out_sph$Theta)

brisc_out_gau <- BRISC_estimation(coords, y, x, cov.model = "gaussian")
print(brisc_out_gau$Theta)


# Matern covariance only one that converges
# Mat
set.seed(123)
est_matern_rfgls <- RFGLS_estimate_spatial(
  coords, 
  y, 
  x, 
  ntree = 50, 
  cov.model = "matern", 
  nthsize = 20, 
  sigma.sq = 1132.71,   # Spatial variance from m.fit
  tau.sq = 118.32,      # Nugget from m.fit
  phi = 15152.49,        # Spatial range from m.fit
  nu = 4.9            # Smoothness from m.fit
)



# Extract predictions
predictions_known_cov_mat_rfgls <- est_matern_rfgls$predicted

# View the results (predictions)
head(predictions_known_cov_mat_rfgls)


# Assuming you have predictions for both models and the true values y
rmse_matern <- sqrt(mean((y - est_matern_rfgls$predicted)^2))

cat("RMSE (Matern):", rmse_matern, "\n")

# Defining matern model parameters
sigma_sq <- 1132.71
tau_sq <- 118.32
phi <- 15152.49
nu <- 4.9 





# Parameter tuning for RF-GLS
# Calculate median distance between points for better phi initialization
med_dist <- median(dist(coords))
cat("Median distance between points:", med_dist, "\n")

cat("Testing basic RFGLS model...\n")
test_model <- try({
  RFGLS_estimate_spatial(
    coords, y, x,
    ntree = 100,
    mtry = 2,
    nthsize = 20,
    cov.model = "matern",
    sigma.sq = sigma_sq,
    tau.sq = tau_sq,
    phi = phi,
    nu = nu,
    param_estimate = FALSE  # Keep parameters fixed
  )
})

if(!inherits(test_model, "try-error") && !is.null(test_model$fitted)) {
  cat("Basic model successful, proceeding with tuning...\n")
  
  # Tuning mtry
  set.seed(123)
  mtry_values <- 2:min(4, ncol(x))
  oob_errors <- numeric(length(mtry_values))
  
  cat("Tuning mtry...\n")
  for(i in seq_along(mtry_values)) {
    model <- try({
      RFGLS_estimate_spatial(
        coords, y, x,
        ntree = 100,
        mtry = mtry_values[i],
        nthsize = 20,
        cov.model = "matern",
        sigma.sq = sigma_sq,
        tau.sq = tau_sq,
        phi = phi,
        nu = nu,
        param_estimate = FALSE
      )
    })
    
    if(!inherits(model, "try-error") && !is.null(model$fitted)) {
      oob_errors[i] <- mean((y - model$fitted)^2)
      cat("mtry =", mtry_values[i], "OOB Error =", oob_errors[i], "\n")
    }
  }
  
  best_mtry <- if(any(!is.na(oob_errors))) mtry_values[which.min(oob_errors)] else 2
  
  # Now tune ntree with best mtry
  tree_values <- c(50, 100, 200, 300)  # Reduced set for faster tuning
  oob_errors <- numeric(length(tree_values))
  
  cat("\nTuning ntree...\n")
  for(i in seq_along(tree_values)) {
    model <- try({
      RFGLS_estimate_spatial(
        coords, y, x,
        ntree = tree_values[i],
        mtry = best_mtry,
        nthsize = 20,
        cov.model = "matern",
        sigma.sq = sigma_sq,
        tau.sq = tau_sq,
        phi = phi,
        nu = nu,
        param_estimate = FALSE
      )
    })
    
    if(!inherits(model, "try-error") && !is.null(model$fitted)) {
      oob_errors[i] <- mean((y - model$fitted)^2)
      cat("ntree =", tree_values[i], "OOB Error =", oob_errors[i], "\n")
    }
  }
  
  best_ntree <- if(any(!is.na(oob_errors))) tree_values[which.min(oob_errors)] else 100
  
} else {
  cat("RFGLS model failed to converge. Using default values.\n")
  best_mtry <- 2
  best_ntree <- 100
  best_nthsize <- 20
}

# Print final parameters
cat("\nFinal tuned parameters for RF-GLS:\n")
cat("mtry:", best_mtry, "\n")
cat("ntree:", best_ntree, "\n")
cat("nthsize:", best_nthsize, "\n")
cat("Spatial parameters used:\n")
cat("sigma_sq:", sigma_sq, "\n")
cat("tau_sq:", tau_sq, "\n")
cat("phi:", phi, "\n")
cat("nu:", nu, "\n")


# Model selection with RF-GLS 
# Start with all predictors
current_predictors <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")
model_list <- list()
performance_metrics <- data.frame(
  variables_removed = character(),
  remaining_vars = character(),
  mse = numeric(),
  rsq = numeric(),
  stringsAsFactors = FALSE
)

set.seed(123)
coords <- as.matrix(model_data[, c("X", "Y")])
y <- model_data$mean_Antall
x <- as.matrix(model_data[, current_predictors])

# Fit initial RF-GLS model
initial_model <- RFGLS_estimate_spatial(
  coords, y, x,
  ntree = best_ntree, mtry = min(best_mtry, length(current_predictors)), nthsize = best_nthsize,
  cov.model = "matern", sigma.sq = sigma_sq, tau.sq = tau_sq, phi = phi, nu = nu
)
# Check for fitted values
fitted_vals <- NULL
if (!is.null(initial_model$fitted) && is.numeric(initial_model$fitted)) {
  fitted_vals <- initial_model$fitted
} else if (!is.null(initial_model$predicted) && is.numeric(initial_model$predicted)) {
  fitted_vals <- initial_model$predicted
} else {
  stop("No fitted values found in initial_model")
}

model_list[[1]] <- initial_model
performance_metrics[1, ] <- list(
  variables_removed = "none",
  remaining_vars = paste(current_predictors, collapse = ", "),
  mse = mean((y - fitted_vals)^2),
  rsq = cor(y, fitted_vals)^2
)

removable_vars <- setdiff(current_predictors, c("X", "Y"))

for (i in 1:(length(removable_vars))) {
  # Only consider removable variables for elimination
  drop_mse <- rep(NA, length(removable_vars))
  for (j in seq_along(removable_vars)) {
    test_predictors <- setdiff(current_predictors, removable_vars[j])
    x_test <- as.matrix(model_data[, test_predictors])
    set.seed(123 + i + j)
    test_model <- try(RFGLS_estimate_spatial(
      coords, y, x_test,
      ntree = best_ntree, mtry = min(best_mtry, length(test_predictors)), nthsize = best_nthsize,
      cov.model = "matern", sigma.sq = sigma_sq, tau.sq = tau_sq, phi = phi, nu = nu
    ), silent = TRUE)
    if (!inherits(test_model, "try-error")) {
      test_fitted <- NULL
      if (!is.null(test_model$fitted) && is.numeric(test_model$fitted)) {
        test_fitted <- test_model$fitted
      } else if (!is.null(test_model$predicted) && is.numeric(test_model$predicted)) {
        test_fitted <- test_model$predicted
      }
      if (!is.null(test_fitted)) {
        drop_mse[j] <- mean((y - test_fitted)^2)
      }
    }
  }
  # Remove the variable whose removal gives the lowest MSE (least important)
  if (all(is.na(drop_mse))) break  # Stop if all models failed
  least_important_idx <- which.min(drop_mse)
  least_important <- removable_vars[least_important_idx]
  current_predictors <- setdiff(current_predictors, least_important)
  removable_vars <- setdiff(removable_vars, least_important)
  x_new <- as.matrix(model_data[, current_predictors])
  set.seed(123 + i)
  new_model <- try(RFGLS_estimate_spatial(
    coords, y, x_new,
    ntree = best_ntree, mtry = min(best_mtry, length(current_predictors)), nthsize = best_nthsize,
    cov.model = "matern", sigma.sq = sigma_sq, tau.sq = tau_sq, phi = phi, nu = nu
  ), silent = TRUE)
  new_fitted <- NULL
  if (!inherits(new_model, "try-error")) {
    if (!is.null(new_model$fitted) && is.numeric(new_model$fitted)) {
      new_fitted <- new_model$fitted
    } else if (!is.null(new_model$predicted) && is.numeric(new_model$predicted)) {
      new_fitted <- new_model$predicted
    }
  }
  model_list[[i + 1]] <- new_model
  performance_metrics[i + 1, ] <- list(
    variables_removed = least_important,
    remaining_vars = paste(current_predictors, collapse = ", "),
    mse = if (!is.null(new_fitted)) mean((y - new_fitted)^2) else NA,
    rsq = if (!is.null(new_fitted)) cor(y, new_fitted)^2 else NA
  )
}

# Calculate relative change in MSE
performance_metrics$mse_change <- c(0, diff(performance_metrics$mse))
performance_metrics$relative_mse_change <- c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)])

# Find optimal model (as before)
optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
if(is.na(optimal_index)) optimal_index <- 1

cat("\nOptimal model found at step", optimal_index - 1, "variables removed\n")
cat("Variables in optimal model:", performance_metrics$remaining_vars[optimal_index], "\n")
cat("MSE of optimal model:", performance_metrics$mse[optimal_index], "\n")
cat("R-squared of optimal model:", performance_metrics$rsq[optimal_index], "\n")

# plot
# Create a step index for plotting
performance_metrics$step <- seq_len(nrow(performance_metrics)) - 1

# For x-axis labels, use the variable removed at each step (first is "none")
performance_metrics$label <- performance_metrics$variables_removed

# Optionally, make the label a factor to preserve order
performance_metrics$label <- factor(performance_metrics$label, levels = performance_metrics$label)

# Reshape to long format
performance_long <- performance_metrics %>%
  dplyr::select(label, mse, rsq) %>%
  pivot_longer(cols = c(mse, rsq), names_to = "metric", values_to = "value")

# Make sure label is a factor for correct x-axis order
performance_long$label <- factor(performance_long$label, levels = performance_metrics$label)

performance_long_norm <- performance_long %>%
  group_by(metric) %>%
  mutate(norm_value = (value - min(value, na.rm = TRUE)) / (max(value, na.rm = TRUE) - min(value, na.rm = TRUE)))

ggplot(performance_long_norm, aes(x = label, y = norm_value, group = metric, color = metric)) +
  geom_line() +
  geom_point() +
  labs(
    x = "Variable removed (in order)",
    y = "Normalized Performance",
    title = "Normalized Model performance during variable selection"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
#if(is.na(optimal_index)) optimal_index <- 1

# optimal index, highest R squared andlowest MSE
optimal_index <- which.max(performance_metrics$rsq)
# or, for lowest MSE:
# optimal_index <- which.min(performance_metrics$mse)

ggplot(performance_long, aes(x = label, y = value, group = metric, color = metric)) +
  geom_line() +
  geom_point() +
  facet_wrap(~metric, scales = "free_y", ncol = 1,
             labeller = as_labeller(c(mse = "Mean Squared Error (MSE)", rsq = expression(R^2)))) +
  geom_vline(xintercept = optimal_index + 1, linetype = "dashed", color = "black") +
  labs(
    x = "Variable removed (in order)",
    y = "Performance",
    title = "Model performance during variable selection, RF-GLS") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

metric_labels <- list(
  mse = "MSE",
  rsq = "R^2"
)

var_labels <- c(
  "wspd90" = "Current Speed",
  "bedpar" = "Bed PAR",
  "slope" = "Slope",
  "curv500" = "Curvature",
  "swm" = "Wave Exposure",
  "DEM25Norge" = "Depth",
  "X" = "X",
  "Y" = "Y",
  "none" = "None"
)

performance_long$label_pretty <- var_labels[as.character(performance_long$label)]
# Make sure the order is preserved
performance_long$label_pretty <- factor(performance_long$label_pretty, levels = var_labels[levels(performance_long$label)])

performance_long <- performance_long %>%
  mutate(
    metric_pretty = case_when(
      metric == "mse" ~ "MSE",
      metric == "rsq" ~ "R^2",
      TRUE ~ metric
    )
  )


model_selection_rfgls <- ggplot(performance_long, aes(x = label_pretty, y = value, group = metric_pretty, color = metric_pretty)) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~metric_pretty, scales = "free_y", ncol = 1,
    labeller = label_parsed
  ) +
  geom_vline(xintercept = optimal_index + 1, linetype = "dashed", color = "black") +
  labs(
    x = "",
    y = "Performance",
    title = "A) RF-GLS"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )

#### end of model selection for RF-GLS





# k-fold CV, randomForest-GLS
# Set a single master seed at the start
set.seed(123)

# Number of folds and simulations
k <- 5
num_simulations <- 200

# Initialize storage for performance metrics across simulations
all_rmse_values <- vector("list", length = num_simulations)
all_crmse_values <- vector("list", length = num_simulations)
all_spearman_rho <- vector("list", length = num_simulations)
all_oob_errors <- vector("list", length = num_simulations)
all_mean_error_values <- vector("list", length = num_simulations)
all_std_values <- vector("list", length = num_simulations)
all_nsd_values <- vector("list", length = num_simulations)
all_obs_pred <- data.frame(observed = numeric(), predicted = numeric())

# Pre-generate all fold assignments
cat("Generating fold assignments...\n")
all_folds <- lapply(1:num_simulations, function(sim) {
  set.seed(123 + sim)
  createFolds(model_data$mean_Antall, k = k, list = TRUE)
})

for (sim in 1:num_simulations) {
  cat("Running Simulation", sim, "\n")
  
  # Use pre-generated folds
  folds <- all_folds[[sim]]
  
  # Initialize storage for each fold
  rmse_values <- vector("list", length = k)
  crmse_values <- vector("list", length = k)
  spearman_rho_values <- vector("list", length = k)
  oob_errors <- vector("list", length = k)
  mean_error_values <- vector("list", length = k)
  std_values <- vector("list", length = k)
  nsd_values <- vector("list", length = k)
  
  for (i in 1:k) {
    cat("  Processing Fold", i, "\n")
    
    # Set reproducible seed for this specific fold
    set.seed(123 + sim*1000 + i)
    
    # Partition the data into training and testing sets
    test_indices <- folds[[i]]
    train_indices <- setdiff(1:nrow(model_data), test_indices)
    
    train_data <- model_data[train_indices, ]
    test_data <- model_data[test_indices, ]
    
    # Extract coordinates, response, and covariates
    coords_train <- as.matrix(train_data[, c("X", "Y")])
    y_train <- train_data$mean_Antall
    x_train <- as.matrix(train_data[, c("swm", "bedpar", "curv500", "slope", "X", "Y")])
    
    coords_test <- as.matrix(test_data[, c("X", "Y")])
    y_test <- test_data$mean_Antall
    x_test <- as.matrix(test_data[, c("swm", "bedpar", "curv500", "slope", "X", "Y")])
    
    # Use defined covariance parameters
    sigma_sq <- 1132.71
    tau_sq <- 118.32  
    phi <- 15152.49     
    nu <- 4.9
    
    # Train the RFGLS model
    est_matern_rfgls <- RFGLS_estimate_spatial(
      coords_train, y_train, x_train, Xtest = x_test, ntree = 100, mtry = 2, cov.model = "matern", nthsize = 20, 
      sigma.sq = sigma_sq, tau.sq = tau_sq, phi = phi, nu = nu
    )
    
    # Make predictions
    predictions <- est_matern_rfgls$predicted
    
    # Store observed and predicted values for plotting
    all_obs_pred <- rbind(
      all_obs_pred,
      data.frame(observed = y_test, predicted = predictions)
    )
    
    # Calculate metrics for this fold
    rmse_values[[i]] <- sqrt(mean((y_test - predictions)^2))
    
    mean_obs <- mean(y_test)
    mean_pred <- mean(predictions)
    crmse_values[[i]] <- sqrt(mean(((y_test - mean_obs) - (predictions - mean_pred))^2))
    
    spearman_rho_values[[i]] <- cor(y_test, predictions, method = "spearman")
    mean_error_values[[i]] <- mean(y_test - predictions)
    std_values[[i]] <- sd(predictions)
    nsd_values[[i]] <- std_values[[i]] / sd(y_test)
    oob_errors[[i]] <- mean((y_train - est_matern_rfgls$fitted)^2)
    
    cat("  ✓ Fold", i, "completed\n")
  }
  
  # Store results for this simulation
  all_rmse_values[[sim]] <- unlist(rmse_values)
  all_crmse_values[[sim]] <- unlist(crmse_values)
  all_spearman_rho[[sim]] <- unlist(spearman_rho_values)
  all_oob_errors[[sim]] <- unlist(oob_errors)
  all_mean_error_values[[sim]] <- unlist(mean_error_values)
  all_std_values[[sim]] <- unlist(std_values)
  all_nsd_values[[sim]] <- unlist(nsd_values)
  
  cat("✓ Simulation", sim, "completed\n")
}

# Calculate final metrics
mean_rmse <- mean(unlist(all_rmse_values))
mean_crmse <- mean(unlist(all_crmse_values))
mean_spearman <- mean(unlist(all_spearman_rho))
mean_oob_error <- mean(unlist(all_oob_errors))
mean_mean_error <- mean(unlist(all_mean_error_values))
mean_std <- mean(unlist(all_std_values))
mean_nsd <- mean(unlist(all_nsd_values))

# Print results
cat("\nFinal Results:\n")
cat("Average RMSE across all simulations:", mean_rmse, "\n")
cat("Average CRMSE across all simulations:", mean_crmse, "\n")
cat("Average Spearman rho across all simulations:", mean_spearman, "\n")
cat("Average OOB error across all simulations:", mean_oob_error, "\n")
cat("Average Mean Error across all simulations:", mean_mean_error, "\n")
cat("Average Standard Deviation across all simulations:", mean_std, "\n")
cat("Average Normalized Standard Deviation across all simulations:", mean_nsd, "\n")

# Create final results dataframe
rf_gls <- data.frame(
  rmse = mean_rmse,  
  crmse = mean_crmse,  
  spear = mean_spearman,
  me = mean_mean_error,
  std = mean_std,
  nstd = mean_nsd,
  model = "RF GLS"
)

summary_df_rfgls <- all_obs_pred %>%
  group_by(observed) %>%
  summarise(
    mean_predicted = mean(predicted, na.rm = TRUE),
    median_predicted = median(predicted, na.rm = TRUE),
    n = n()
  ) %>%
  ungroup()


Figure_4A <- ggplot(summary_df_rfgls, aes(x = observed, y = mean_predicted)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x = "",
    y = "Mean Predicted Density",
    title = "A) RF-GLS"
  ) +
  theme_classic() +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 18))


Figure_4A






# SRF
head(model_data)

set.seed(123)
# Split data into 80% training, 20% testing
train_index <- createDataPartition(model_data$mean_Antall, p = 0.8, list = FALSE)
training_data <- model_data[train_index, ]
testing_data <- model_data[-train_index, ]


set.seed(123)

control <- trainControl(
  method = "cv",
  number = 5,
  search = "random")

tune_length <- 10

# tuning mtry
set.seed(123)
mtry_values <- 1:5  
oob_errors <- numeric(length(mtry_values))

for (i in seq_along(mtry_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + X + Y,
    data = training_data,
    mtry = mtry_values[i],
    ntree = 500
  )
  oob_errors[i] <- rf_model$mse[rf_model$ntree]
}
best_mtry <- mtry_values[which.min(oob_errors)]
print(best_mtry)

# tuning ntree
set.seed(123)
tree_values <- seq(100, 1000, by = 100)  
oob_errors <- numeric(length(tree_values))

for (i in seq_along(tree_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + X + Y,
    data = training_data,
    mtry = best_mtry,
    ntree = tree_values[i]
  )
  oob_errors[i] <- rf_model$mse[rf_model$ntree]
}
best_ntree <- tree_values[which.min(oob_errors)]
print(best_ntree)

# tuning maxnodes
set.seed(123)
node_values <- seq(5, 50, by = 5)
oob_errors <- numeric(length(node_values))

for (i in seq_along(node_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + X + Y,
    data = training_data,
    mtry = best_mtry,
    ntree = best_ntree,
    maxnodes = node_values[i]
  )
  oob_errors[i] <- rf_model$mse[rf_model$ntree]
}
best_maxnodes <- node_values[which.min(oob_errors)]
print(best_maxnodes)

# train optimised model with results from tuning
set.seed(123)

final_rf_srf <- randomForest(
  mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + X + Y,
  data = model_data,
  mtry = best_mtry,
  ntree = best_ntree,
  maxnodes = best_maxnodes,
  importance = TRUE
)

final_rf_srf


# Plot OOB error vs. Number of Trees
plot(final_rf_srf, main = "OOB Error vs. Number of Trees")

# Variable Importance
varImpPlot(final_rf_srf)


# Model selection
set.seed(123)

model_list <- list()
performance_metrics <- data.frame(
  variables_removed = character(),
  remaining_vars = character(),
  mse = numeric(),
  rsq = numeric(),
  stringsAsFactors = FALSE
)

# Start with full model
current_formula <- mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + X + Y
current_predictors <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")
model_list[[1]] <- final_rf_srf

# Store initial performance
performance_metrics[1, ] <- list(
  variables_removed = "none",
  remaining_vars = paste(current_predictors, collapse = ", "),
  mse = min(final_rf_srf$mse),
  rsq = max(final_rf_srf$rsq)
)

# Define which variables can be removed (not X or Y)
removable_vars <- setdiff(current_predictors, c("X", "Y"))

for (i in 1:length(removable_vars)) {
  # Only consider removable variables for elimination
  drop_mse <- rep(NA, length(removable_vars))
  for (j in seq_along(removable_vars)) {
    test_predictors <- setdiff(current_predictors, removable_vars[j])
    current_formula <- as.formula(paste("mean_Antall ~", paste(test_predictors, collapse = " + ")))
    set.seed(123 + i + j)
    test_model <- randomForest(
      current_formula,
      data = model_data,
      mtry = min(best_mtry, length(test_predictors)),
      ntree = best_ntree,
      maxnodes = best_maxnodes,
      importance = TRUE
    )
    drop_mse[j] <- min(test_model$mse)
  }
  # Remove the variable whose removal gives the lowest MSE (least important)
  least_important_idx <- which.min(drop_mse)
  least_important <- removable_vars[least_important_idx]
  current_predictors <- setdiff(current_predictors, least_important)
  removable_vars <- setdiff(removable_vars, least_important)
  current_formula <- as.formula(paste("mean_Antall ~", paste(current_predictors, collapse = " + ")))
  set.seed(123 + i)
  new_model <- randomForest(
    current_formula,
    data = model_data,
    mtry = min(best_mtry, length(current_predictors)),
    ntree = best_ntree,
    maxnodes = best_maxnodes,
    importance = TRUE
  )
  model_list[[i + 1]] <- new_model
  performance_metrics[i + 1, ] <- list(
    variables_removed = least_important,
    remaining_vars = paste(current_predictors, collapse = ", "),
    mse = min(new_model$mse),
    rsq = max(new_model$rsq)
  )
}

# Calculate relative change in MSE
performance_metrics$mse_change <- c(0, diff(performance_metrics$mse))
performance_metrics$relative_mse_change <- c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)])

# Print results
print("Model Selection Results:")
print(performance_metrics)


# Find optimal model based on relative change in MSE
# Consider a model optimal if removing the next variable causes >5% increase in MSE
optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
if(is.na(optimal_index)) optimal_index <- 1  # If no clear threshold, keep full model

cat("\nOptimal model found at step", optimal_index - 1, "variables removed\n")
cat("Variables in optimal model:", performance_metrics$remaining_vars[optimal_index], "\n")
cat("MSE of optimal model:", performance_metrics$mse[optimal_index], "\n")
cat("R-squared of optimal model:", performance_metrics$rsq[optimal_index], "\n")

# Store the optimal model
optimal_rf_model <- model_list[[optimal_index]]

# Variable importance plot for optimal model
varImpPlot(optimal_rf_model, main = "Variable Importance - Optimal Model")

# Create summary table of variable elimination process
model_selection_summary <- data.frame(
  Step = 0:(nrow(performance_metrics)-1),
  Variable_Removed = c("None", performance_metrics$variables_removed[-nrow(performance_metrics)]),
  MSE = performance_metrics$mse,
  MSE_Change_Percent = c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)] * 100),
  R_squared = performance_metrics$rsq,
  Remaining_Variables = performance_metrics$remaining_vars
)


# Add a column for the number of variables remaining
model_selection_summary <- model_selection_summary %>%
  mutate(
    n_vars_remaining = sapply(strsplit(Remaining_Variables, ","), function(x) sum(trimws(x) != ""))
  )

# plot of model selection procedure

# Define pretty variable labels (reuse or adjust as needed)
var_labels <- c(
  "DEM25Norge" = "Depth",
  "curv500"    = "Curvature",
  "bedpar"     = "Bed PAR",
  "slope"      = "Slope",
  "swm"        = "Wave Exposure",
  "wspd90"     = "Current Speed",
  "X"          = "X",
  "Y"          = "Y",
  "none"       = "None"
)

# Ensure all "none" are lowercase for consistency
performance_metrics$variables_removed <- tolower(performance_metrics$variables_removed)
var_labels["none"] <- "None"  # Ensure mapping exists

# Create a step index for plotting
performance_metrics$step <- seq_len(nrow(performance_metrics)) - 1

# For x-axis labels, use the variable removed at each step (first is "none")
performance_metrics$label <- performance_metrics$variables_removed

# Optionally, make the label a factor to preserve order
performance_metrics$label <- factor(performance_metrics$label, levels = performance_metrics$label)

# Reshape to long format
performance_long_srf <- performance_metrics %>%
  dplyr::select(label, mse, rsq) %>%
  pivot_longer(cols = c(mse, rsq), names_to = "metric", values_to = "value")

var_labels["dem25norge"] <- "Depth"

# Map pretty labels for variables
performance_long_srf$label_pretty <- var_labels[as.character(performance_long_srf$label)]

# Set factor levels for label_pretty in order of appearance (first occurrence only)
pretty_levels <- performance_long_srf$label_pretty[!duplicated(performance_long_srf$label_pretty)]
performance_long_srf$label_pretty <- factor(performance_long_srf$label_pretty, levels = pretty_levels)

# Make pretty metric labels
performance_long_srf <- performance_long_srf %>%
  mutate(
    metric_pretty = case_when(
      metric == "mse" ~ "MSE",
      metric == "rsq" ~ "R^2",
      TRUE ~ metric
    )
  )


#optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
#  if(is.na(optimal_index)) optimal_index <- 1
optimal_index <- which.max(performance_metrics$rsq)

# Find the corresponding labels for steps up to the optimal model
steps_to_keep <- 0:optimal_index
labels_to_keep <- as.character(performance_metrics$variables_removed[steps_to_keep + 1]) # +1 for 1-based indexing

# Filter the long data
plot_data <- performance_long_srf %>%
  filter(label %in% labels_to_keep)

plot_data$label_pretty <- var_labels[as.character(plot_data$label)]
pretty_levels <- plot_data$label_pretty[!duplicated(plot_data$label_pretty)]
plot_data$label_pretty <- factor(plot_data$label_pretty, levels = pretty_levels)

optimal_label <- plot_data$label_pretty[plot_data$label == performance_metrics$variables_removed[optimal_index + 1]][1]
# Add a step index to your long data if not already present
performance_long_srf$step <- rep(performance_metrics$step, each = 2)

# Filter to only steps up to and including the optimal model
plot_data <- performance_long_srf %>%
  filter(step <= optimal_index)

plot_data <- plot_data %>%
  filter(!is.na(label_pretty))

tail(plot_data$label_pretty)

optimal_label <- tail(plot_data$label_pretty, 1)

model_selection_srf <- ggplot(plot_data, aes(x = label_pretty, y = value, group = metric_pretty, color = metric_pretty)) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~metric_pretty, scales = "free_y", ncol = 1,
    labeller = label_parsed
  ) +
  geom_vline(xintercept = which(levels(plot_data$label_pretty) == optimal_label), linetype = "dashed", color = "black") +
  labs(
    x = "Variable removed (in order)",
    y = "",
    title = "D) SRF"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )


# k-fold CV
set.seed(123)

# Number of folds and simulations
k <- 5
num_simulations <- 200

# Initialize storage for performance metrics across simulations
all_rmse_values <- vector("list", length = num_simulations)
all_oob_errors <- vector("list", length = num_simulations)
all_spearman_rho <- vector("list", length = num_simulations)
all_mean_error_values <- vector("list", length = num_simulations)
all_std_values <- vector("list", length = num_simulations)
all_crmse_values <- vector("list", length = num_simulations)
all_nsd_values <- vector("list", length = num_simulations)
all_obs_pred <- data.frame(observed = numeric(), predicted = numeric())

# Pre-generate all fold assignments
cat("Generating fold assignments...\n")
all_folds <- lapply(1:num_simulations, function(sim) {
  set.seed(123 + sim)
  createFolds(model_data$mean_Antall, k = k, list = TRUE)
})

# Step 1: Run 200 independent simulations
for (sim in 1:num_simulations) {
  cat("Running Simulation", sim, "\n")
  
  # Use pre-generated folds
  folds <- all_folds[[sim]]
  
  # Initialize storage for this simulation
  rmse_values <- vector("list", length = k)
  crmse_values <- vector("list", length = k)
  oob_errors <- vector("list", length = k)
  spearman_rho_values <- vector("list", length = k)
  mean_error_values <- vector("list", length = k)
  std_values <- vector("list", length = k)
  nsd_values <- vector("list", length = k)
  
  # Step 2: Perform k-fold cross-validation for this simulation
  for (i in 1:k) {
    cat("  Processing Fold", i, "\n")
    
    # Set reproducible seed for this specific fold
    set.seed(123 + sim*1000 + i)
    
    # Partition the data into training and testing sets based on the fold
    test_indices <- folds[[i]]
    train_indices <- setdiff(1:nrow(model_data), test_indices)
    
    train_data <- model_data[train_indices, ]
    test_data <- model_data[test_indices, ]
    
    # Extract coordinates, response, and covariates for training and testing
    coords_train <- as.matrix(train_data[, c("X", "Y")])
    y_train <- train_data$mean_Antall
    x_train <- as.matrix(train_data[, c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")])
    
    coords_test <- as.matrix(test_data[, c("X", "Y")])
    y_test <- test_data$mean_Antall
    x_test <- as.matrix(test_data[, c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "X", "Y")])
    
    # Train the randomForest model for this fold
    rf_model <- randomForest(
      mean_Antall ~ DEM25Norge + X + Y,
      data = train_data,
      mtry = best_mtry,
      ntree = best_ntree,
      maxnodes = best_maxnodes
    )
    
    # Make predictions on the test data using the trained model
    predictions <- predict(rf_model, test_data)
    
    # Store observed and predicted values for plotting
    all_obs_pred <- rbind(
      all_obs_pred,
      data.frame(observed = y_test, predicted = predictions)
    )
    
    # Calculate metrics for this fold
    rmse_values[[i]] <- sqrt(mean((y_test - predictions)^2))
    
    mean_obs <- mean(y_test)
    mean_pred <- mean(predictions)
    crmse_values[[i]] <- sqrt(mean(((y_test - mean_obs) - (predictions - mean_pred))^2))
    
    oob_errors[[i]] <- rf_model$mse[best_ntree]
    spearman_rho_values[[i]] <- cor(y_test, predictions, method = "spearman")
    mean_error_values[[i]] <- mean(y_test - predictions)
    std_values[[i]] <- sd(predictions)
    nsd_values[[i]] <- std_values[[i]] / sd(y_test)
    
    cat("  ✓ Fold", i, "completed\n")
  }
  
  # Store results for this simulation
  all_rmse_values[[sim]] <- unlist(rmse_values)
  all_crmse_values[[sim]] <- unlist(crmse_values)
  all_oob_errors[[sim]] <- unlist(oob_errors)
  all_spearman_rho[[sim]] <- unlist(spearman_rho_values)
  all_mean_error_values[[sim]] <- unlist(mean_error_values)
  all_std_values[[sim]] <- unlist(std_values)
  all_nsd_values[[sim]] <- unlist(nsd_values)
  
  cat("✓ Simulation", sim, "completed\n")
}

# Calculate final metrics
mean_rmse <- mean(unlist(all_rmse_values))
mean_crmse <- mean(unlist(all_crmse_values))
mean_oob_error <- mean(unlist(all_oob_errors))
mean_spearman_rho <- mean(unlist(all_spearman_rho))
mean_mean_error <- mean(unlist(all_mean_error_values))
mean_std <- mean(unlist(all_std_values))
mean_nsd <- mean(unlist(all_nsd_values))

# Print results
cat("\nFinal Results:\n")
cat("Average RMSE across all simulations:", mean_rmse, "\n")
cat("Average CRMSE across all simulations:", mean_crmse, "\n")
cat("Average OOB error across all simulations:", mean_oob_error, "\n")
cat("Average Spearman's rho across all simulations:", mean_spearman_rho, "\n")
cat("Average Mean Error across all simulations:", mean_mean_error, "\n")
cat("Average Standard Deviation across all simulations:", mean_std, "\n")
cat("Average Normalized Standard Deviation across all simulations:", mean_nsd, "\n")

# Create final results dataframe
srf <- data.frame(
  rmse = mean_rmse,
  crmse = mean_crmse,
  spear = mean_spearman_rho,
  me = mean_mean_error,
  std = mean_std,
  nstd = mean_nsd,
  model = "SRF"
)

summary_df_srf <- all_obs_pred %>%
  group_by(observed) %>%
  summarise(
    mean_predicted = mean(predicted, na.rm = TRUE),
    median_predicted = median(predicted, na.rm = TRUE),
    n = n()
  ) %>%
  ungroup()


Figure_4D <- ggplot(summary_df_srf, aes(x = observed, y = mean_predicted)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x = "Observed Density",
    y = "",
    title = "D) SRF"
  ) +
  theme_classic() +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 18))

Figure_4D



# RFSP
# Extract coordinates (X, Y)
coords <- coordinates(train_data)

# Convert coordinates to a matrix
coords_matrix <- as.matrix(coords)

# Use nn2 function to find the nearest neighbor for each site
nn_results <- nn2(coords_matrix, k = 2)

# Extract the distances to the nearest neighbors
nearest_distances <- nn_results$nn.dists[, 2]

# Add the nearest neighbor distances to the training dataset
train_data$nearest_distances <- nearest_distances


coords <- coordinates(model_data)
# Convert coordinates to a matrix
coords_matrix <- as.matrix(coords)

# Use nn2 function to find the nearest neighbor for each site
nn_results <- nn2(coords_matrix, k = 2)

# Extract the distances to the nearest neighbors
nearest_distances <- nn_results$nn.dists[, 2]

# Add the nearest neighbor distances to the training dataset
model_data$nearest_distances <- nearest_distances


# tuning
set.seed(123)

control <- trainControl(
  method = "cv",
  number = 5,
  search = "random")

tune_length <- 10 

# tuning mtry
set.seed(123)
mtry_values <- 1:5  
oob_errors <- numeric(length(mtry_values))

for (i in seq_along(mtry_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
    data = train_data,
    mtry = mtry_values[i],
    ntree = 500
  )
  
  # Accessing the Mean Squared Error (MSE)
  oob_errors[i] <- min(rf_model$mse)
}

best_mtry <- mtry_values[which.min(oob_errors)]
print(best_mtry)

# tuning ntree
set.seed(123)
tree_values <- seq(100, 1000, by = 100)  
oob_errors <- numeric(length(tree_values))

for (i in seq_along(tree_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
    data = train_data,
    mtry = best_mtry,
    ntree = tree_values[i]
  )
  oob_errors[i] <- min(rf_model$mse)  # Get lowest OOB MSE
}

best_ntree <- tree_values[which.min(oob_errors)]
print(best_ntree)

# tuning maxnodes
set.seed(123)
node_values <- seq(5, 50, by = 5)
oob_errors <- numeric(length(node_values))

for (i in seq_along(node_values)) {
  rf_model <- randomForest(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
    data = train_data,
    mtry = best_mtry,
    ntree = best_ntree,
    maxnodes = node_values[i]
  )
  oob_errors[i] <- min(rf_model$mse)  # Get lowest OOB MSE
}

best_maxnodes <- node_values[which.min(oob_errors)]
print(best_maxnodes)

# RFSP model
set.seed(123)

final_rfsp <- randomForest(
  mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
  data = model_data,
  mtry = best_mtry,
  ntree = best_ntree,
  maxnodes = best_maxnodes,
  importance = TRUE
)

# Plot OOB error vs. Number of Trees
plot(final_rfsp, main = "OOB Error vs. Number of Trees")

# Variable Importance
varImpPlot(final_rfsp)





# Model selection
set.seed(123)

model_list <- list()
performance_metrics <- data.frame(
  variables_removed = character(),
  remaining_vars = character(),
  mse = numeric(),
  rsq = numeric(),
  stringsAsFactors = FALSE
)

# Start with full model
current_formula <- mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances
current_predictors <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "nearest_distances")
model_list[[1]] <- final_rfsp

# Store initial performance
performance_metrics[1, ] <- list(
  variables_removed = "none",
  remaining_vars = paste(current_predictors, collapse = ", "),
  mse = min(final_rfsp$mse),
  rsq = max(final_rfsp$rsq)
)

# Define which variables cannot be removed (nearest_distances)
removable_vars <- setdiff(current_predictors, c("nearest_distances"))

for (i in 1:length(removable_vars)) {
  # Only consider removable variables for elimination
  drop_mse <- rep(NA, length(removable_vars))
  for (j in seq_along(removable_vars)) {
    test_predictors <- setdiff(current_predictors, removable_vars[j])
    current_formula <- as.formula(paste("mean_Antall ~", paste(test_predictors, collapse = " + ")))
    set.seed(123 + i + j)
    test_model <- randomForest(
      current_formula,
      data = model_data,
      mtry = min(best_mtry, length(test_predictors)),
      ntree = best_ntree,
      maxnodes = best_maxnodes,
      importance = TRUE
    )
    drop_mse[j] <- min(test_model$mse)
  }
  # Remove the variable whose removal gives the lowest MSE (least important)
  least_important_idx <- which.min(drop_mse)
  least_important <- removable_vars[least_important_idx]
  current_predictors <- setdiff(current_predictors, least_important)
  removable_vars <- setdiff(removable_vars, least_important)
  current_formula <- as.formula(paste("mean_Antall ~", paste(current_predictors, collapse = " + ")))
  set.seed(123 + i)
  new_model <- randomForest(
    current_formula,
    data = model_data,
    mtry = min(best_mtry, length(current_predictors)),
    ntree = best_ntree,
    maxnodes = best_maxnodes,
    importance = TRUE
  )
  model_list[[i + 1]] <- new_model
  performance_metrics[i + 1, ] <- list(
    variables_removed = least_important,
    remaining_vars = paste(current_predictors, collapse = ", "),
    mse = min(new_model$mse),
    rsq = max(new_model$rsq)
  )
}

# Calculate relative change in MSE
performance_metrics$mse_change <- c(0, diff(performance_metrics$mse))
performance_metrics$relative_mse_change <- c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)])

# Print results
print("Model Selection Results:")
print(performance_metrics)

# Plot MSE vs number of variables
plot(1:nrow(performance_metrics), performance_metrics$mse,
     type = "b", pch = 16,
     xlab = "Number of Variables Removed",
     ylab = "Mean Squared Error",
     main = "Model Selection: MSE vs Variables Removed")

# Plot R-squared vs number of variables
plot(1:nrow(performance_metrics), performance_metrics$rsq,
     type = "b", pch = 16,
     xlab = "Number of Variables Removed",
     ylab = "R-squared",
     main = "Model Selection: R-squared vs Variables Removed")

# Find optimal model based on relative change in MSE
# Consider a model optimal if removing the next variable causes >5% increase in MSE
optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
if(is.na(optimal_index)) optimal_index <- 1  # If no clear threshold, keep full model

cat("\nOptimal model found at step", optimal_index - 1, "variables removed\n")
cat("Variables in optimal model:", performance_metrics$remaining_vars[optimal_index], "\n")
cat("MSE of optimal model:", performance_metrics$mse[optimal_index], "\n")
cat("R-squared of optimal model:", performance_metrics$rsq[optimal_index], "\n")

# Store the optimal model
optimal_rfsp_model <- model_list[[optimal_index]]

# Variable importance plot for optimal model
varImpPlot(optimal_rfsp_model, main = "Variable Importance - Optimal Model")

# Create summary table of variable elimination process for RFSP
model_selection_summary_sp <- data.frame(
  Step = 0:(nrow(performance_metrics)-1),
  Variable_Removed = c("None", "slope", "bedpar", "nearest_distances", "curv500", "DEM25Norge", "wspd90"),
  MSE = performance_metrics$mse,
  MSE_Change_Percent = c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)] * 100),
  R_squared = performance_metrics$rsq,
  Remaining_Variables = performance_metrics$remaining_vars
)

# Save table to CSV for easy import to manuscript
#write.csv(model_selection_summary_sp, "model_selection_summary_RFSP.csv", row.names = FALSE)
# plot of model seelction procedure

# Define pretty variable labels (reuse or adjust as needed)
var_labels <- c(
  "DEM25Norge" = "Depth",
  "curv500"    = "Curvature",
  "bedpar"     = "Bed PAR",
  "slope"      = "Slope",
  "swm"        = "Wave Exposure",
  "wspd90"     = "Current Speed",
  "X"          = "X",
  "Y"          = "Y",
  "none"       = "None"
)

# Ensure all "none" are lowercase for consistency
performance_metrics$variables_removed <- tolower(performance_metrics$variables_removed)
var_labels["none"] <- "None"  # Ensure mapping exists
var_labels["dem25norge"] <- "Depth"  # In case of lowercased names

# Add a step index
performance_metrics$step <- seq_len(nrow(performance_metrics)) - 1

# For x-axis labels, use the variable removed at each step (first is "none")
performance_metrics$label <- performance_metrics$variables_removed

# Reshape to long format
performance_long_rfsp <- performance_metrics %>%
  dplyr::select(label, mse, rsq, step) %>%
  pivot_longer(cols = c(mse, rsq), names_to = "metric", values_to = "value")

# Map pretty labels for variables
performance_long_rfsp$label_pretty <- var_labels[as.character(performance_long_rfsp$label)]

# Make pretty metric labels
performance_long_rfsp <- performance_long_rfsp %>%
  mutate(
    metric_pretty = case_when(
      metric == "mse" ~ "MSE",
      metric == "rsq" ~ "R^2",
      TRUE ~ metric
    )
  )

#optimal_index <- which(performance_metrics$relative_mse_change > 0.05)[1] - 1
#if(is.na(optimal_index)) optimal_index <- 1

optimal_index <- which.max(performance_metrics$rsq)

# Filter to only steps up to and including the optimal model
plot_data <- performance_long_rfsp %>%
  filter(step <= optimal_index) %>%
  filter(!is.na(label_pretty))

# Set factor levels for label_pretty in order of appearance
pretty_levels <- plot_data$label_pretty[!duplicated(plot_data$label_pretty)]
plot_data$label_pretty <- factor(plot_data$label_pretty, levels = pretty_levels)

# The last label is where the dashed line should go
optimal_label <- tail(plot_data$label_pretty, 1)

model_selection_rfsp <- ggplot(plot_data, aes(x = label_pretty, y = value, group = metric_pretty, color = metric_pretty)) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~metric_pretty, scales = "free_y", ncol = 1,
    labeller = label_parsed
  ) +
  geom_vline(xintercept = which(levels(plot_data$label_pretty) == optimal_label), linetype = "dashed", color = "black") +
  labs(
    x = "Variable removed (in order)",
    y = "Performance",
    title = "C) RFSP"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )



# k-fold CV 
set.seed(123)

k <- 5
num_simulations <- 200

# Initialize storage for performance metrics across simulations
all_rmse_values <- vector("list", length = num_simulations)
all_oob_errors <- vector("list", length = num_simulations)
all_spearman_rho <- vector("list", length = num_simulations)
all_mean_error_values <- vector("list", length = num_simulations)
all_std_values <- vector("list", length = num_simulations)
all_crmse_values <- vector("list", length = num_simulations)
all_nsd_values <- vector("list", length = num_simulations)
all_obs_pred <- data.frame(observed = numeric(), predicted = numeric())

# Pre-generate all fold assignments
cat("Generating fold assignments...\n")
all_folds <- lapply(1:num_simulations, function(sim) {
  set.seed(123 + sim)
  createFolds(model_data$mean_Antall, k = k, list = TRUE)
})

for (sim in 1:num_simulations) {
  cat("Running Simulation", sim, "\n")
  
  # Use pre-generated folds
  folds <- all_folds[[sim]]
  
  # Initialize storage for this simulation
  rmse_values <- vector("list", length = k)
  crmse_values <- vector("list", length = k)
  oob_errors <- vector("list", length = k)
  spearman_rho_values <- vector("list", length = k)
  mean_error_values <- vector("list", length = k)
  std_values <- vector("list", length = k)
  nsd_values <- vector("list", length = k)
  
  for (i in 1:k) {
    cat("  Processing Fold", i, "\n")
    
    # Set reproducible seed for this specific fold
    set.seed(123 + sim*1000 + i)
    
    # Partition the data into training and testing sets based on the fold
    test_indices <- folds[[i]]
    train_indices <- setdiff(1:nrow(model_data), test_indices)
    
    train_data <- model_data[train_indices, ]
    test_data <- model_data[test_indices, ]
    
    # Extract coordinates, response, and covariates for training and testing
    coords_train <- as.matrix(train_data[, c("X", "Y")])
    y_train <- train_data$mean_Antall
    x_train <- as.matrix(train_data[, c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "nearest_distances")])
    nn_train <- nn2(coords_train, k = 2)
    nearest_distances_train <- nn_train$nn.dists[, 2]
    train_data$nearest_distances <- nearest_distances_train
    
    coords_test <- as.matrix(test_data[, c("X", "Y")])
    y_test <- test_data$mean_Antall
    x_test <- as.matrix(test_data[, c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "nearest_distances")])
    nn_test <- nn2(coords_test, k = 2)
    nearest_distances_test <- nn_test$nn.dists[, 2]
    test_data$nearest_distances <- nearest_distances_test
    
    # Train the randomForest model for this fold
    rf_model <- randomForest(
      mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
      data = train_data,
      mtry = best_mtry,
      ntree = best_ntree,
      maxnodes = best_maxnodes
    )
    
    # Make predictions on the test data using the trained model
    predictions <- predict(rf_model, test_data)
    
    # Store observed and predicted values for plotting
    all_obs_pred <- rbind(
      all_obs_pred,
      data.frame(observed = y_test, predicted = predictions)
    )
    
    # Calculate metrics for this fold
    rmse_values[[i]] <- sqrt(mean((y_test - predictions)^2))
    mean_obs <- mean(y_test)
    mean_pred <- mean(predictions)
    crmse_values[[i]] <- sqrt(mean(((y_test - mean_obs) - (predictions - mean_pred))^2))
    oob_errors[[i]] <- rf_model$mse[best_ntree]
    spearman_rho_values[[i]] <- cor(y_test, predictions, method = "spearman")
    mean_error_values[[i]] <- mean(y_test - predictions)
    std_values[[i]] <- sd(predictions)
    nsd_values[[i]] <- std_values[[i]] / sd(y_test)
    
    cat("  ✓ Fold", i, "completed\n")
  }
  
  # Store results for this simulation
  all_rmse_values[[sim]] <- unlist(rmse_values)
  all_crmse_values[[sim]] <- unlist(crmse_values)
  all_oob_errors[[sim]] <- unlist(oob_errors)
  all_spearman_rho[[sim]] <- unlist(spearman_rho_values)
  all_mean_error_values[[sim]] <- unlist(mean_error_values)
  all_std_values[[sim]] <- unlist(std_values)
  all_nsd_values[[sim]] <- unlist(nsd_values)
  
  cat("✓ Simulation", sim, "completed\n")
}

# Calculate the mean metrics across all simulations
mean_rmse <- mean(unlist(all_rmse_values))
mean_crmse <- mean(unlist(all_crmse_values))
mean_oob_error <- mean(unlist(all_oob_errors))
mean_spearman_rho <- mean(unlist(all_spearman_rho))
mean_mean_error <- mean(unlist(all_mean_error_values))
mean_std <- mean(unlist(all_std_values))
mean_nsd <- mean(unlist(all_nsd_values))

cat("Average RMSE across all simulations:", mean_rmse, "\n")
cat("Average CRMSE across all simulations:", mean_crmse, "\n")
cat("Average OOB error across all simulations:", mean_oob_error, "\n")
cat("Average Spearman's rho across all simulations:", mean_spearman_rho, "\n")
cat("Average Mean Error across all simulations:", mean_mean_error, "\n")
cat("Average Standard Deviation across all simulations:", mean_std, "\n")
cat("Average Normalized Standard Deviation across all simulations:", mean_nsd, "\n")

rfsp <- data.frame(
  rmse = mean_rmse,  
  crmse = mean_crmse,  
  spear = mean_spearman_rho,
  me = mean_mean_error,
  std = mean_std,
  nstd = mean_nsd,
  model = "RFSP"
)

summary_df_rfsp <- all_obs_pred %>%
  group_by(observed) %>%
  summarise(
    mean_predicted = mean(predicted, na.rm = TRUE),
    median_predicted = median(predicted, na.rm = TRUE),
    n = n()
  ) %>%
  ungroup()


Figure_4C <-ggplot(summary_df_rfsp, aes(x = observed, y = mean_predicted)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x = "Observed Density",
    y = "Mean Predicted Density",
    title = "C) RFSP"
  ) +
  theme_classic() +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 18))



# Geographical random forest

# re-setting coords
set.seed(123)
train_index <- createDataPartition(model_data$mean_Antall, p = 0.8, list = FALSE)
train_data <- model_data[train_index, ]
testing_data <- model_data[-train_index, ]

coords <- coordinates(train_data)

# Convert coordinates to a matrix
coords_matrix <- as.matrix(coords)

# Use nn2 function to find the nearest neighbor for each site
nn_results <- nn2(coords_matrix, k = 2)

# Extract the distances to the nearest neighbors
nearest_distances <- nn_results$nn.dists[, 2]

# Add the nearest neighbor distances to the training dataset
train_data$nearest_distances <- nearest_distances


coords <- coordinates(model_data)

# Convert coordinates to a matrix
coords_matrix <- as.matrix(coords)

# Use nn2 function to find the nearest neighbor for each site
nn_results <- nn2(coords_matrix, k = 2)

# Extract the distances to the nearest neighbors
nearest_distances <- nn_results$nn.dists[, 2]

# Add the nearest neighbor distances to the training dataset
model_data$nearest_distances <- nearest_distances



# (reset coords)
coords <- coordinates(train_data)

# Convert coordinates to a matrix
coords_matrix <- as.matrix(coords)



grf_10 <- grf(density_log ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances, dframe=train_data, bw=10,
              kernel="adaptive", coords=coords, geo.weighted = FALSE)

grf_20 <- grf(mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances, dframe=train_data, bw=20,
              kernel="adaptive", coords=coords, geo.weighted = FALSE)

grf_30 <- grf(mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances, dframe=train_data, bw=30,
              kernel="fixed", coords=coords, geo.weighted = FALSE)

grf_40 <- grf(mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances, dframe=train_data, bw=40,
              kernel="adaptive", coords=coords, geo.weighted = FALSE)

grf_50 <- grf(mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances, dframe=train_data, bw=50,
              kernel="adaptive", coords=coords, geo.weighted = FALSE)

# grf 10 identified as best performing model,
# so we use those parameters to fit the 'full' model, with model_data

# coords
coords <- coordinates(train_data)

grf_full_non <- grf(mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
                    dframe = train_data, bw = 10, kernel = "adaptive", coords = coords, geo.weighted = FALSE)

# tuning mtry
set.seed(123)
mtry_values <- 1:5
oob_errors <- numeric(length(mtry_values))

for (i in seq_along(mtry_values)) {
  grf_model <- grf(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
    dframe = train_data,
    bw = 10,
    kernel = "adaptive",
    coords = coords,
    geo.weighted = FALSE,
    mtry = mtry_values[i],
    ntree = 500  # Use a fixed value for ntree during mtry tuning
  )
  oob_errors[i] <- grf_model$Global.Model$prediction.error
}

best_mtry <- mtry_values[which.min(oob_errors)]
print(best_mtry)

print(data.frame(mtry = mtry_values, oob_error = oob_errors))

# tuning ntree
set.seed(123)
tree_values <- seq(100, 1000, by = 100)
oob_errors <- numeric(length(tree_values))

for (i in seq_along(mtry_values)) {
  grf_model <- grf(
    mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances,
    dframe = train_data,
    bw = 10,
    kernel = "adaptive",
    coords = coords,
    geo.weighted = FALSE,
    mtry = mtry_values[i],
    ntree = 500
  )
  print(grf_model$Global.Model$prediction.error)
  oob_errors[i] <- grf_model$Global.Model$prediction.error
}

best_ntree <- tree_values[which.min(oob_errors)]
print(best_ntree)




# Model selection
set.seed(123)

coords <- as.matrix(train_data[, c("X", "Y")])

# Calculate nearest neighbors for training data
nn_results <- nn2(coords, k = 2)
train_data$nearest_distances <- nn_results$nn.dists[, 2]

# Fit the full model
full_formula <- mean_Antall ~ DEM25Norge + curv500 + bedpar + slope + swm + wspd90 + nearest_distances
grf_full_non <- try({
  grf(
    full_formula,
    dframe = train_data,
    bw = 10,
    kernel = "adaptive",
    coords = coords,
    geo.weighted = FALSE,
    mtry = 2,
    ntree = 600
  )
})

# Initialize lists to store results
model_list <- list()
performance_metrics <- data.frame(
  variables_removed = character(),
  remaining_vars = character(),
  mse = numeric(),
  rsq = numeric(),
  stringsAsFactors = FALSE
)

# Start with full model
current_predictors <- c("DEM25Norge", "curv500", "bedpar", "slope", "swm", "wspd90", "nearest_distances")
model_list[[1]] <- grf_full_non

# Calculate initial MSE and R-squared for the full model
initial_predictions <- try({
  predict.grf(
    grf_full_non,
    new.data = train_data,
    x.var.name = "X",
    y.var.name = "Y",
    local.w = 1,
    global.w = 0
  )
})

if(!inherits(initial_predictions, "try-error")) {
  initial_mse <- mean((train_data$mean_Antall - initial_predictions)^2)
  initial_rsq <- 1 - sum((train_data$mean_Antall - initial_predictions)^2) / 
    sum((train_data$mean_Antall - mean(train_data$mean_Antall))^2)
  
  # Store initial performance
  performance_metrics[1, ] <- list(
    variables_removed = "none",
    remaining_vars = paste(current_predictors, collapse = ", "),
    mse = initial_mse,
    rsq = initial_rsq
  )
}

removable_vars <- setdiff(current_predictors, "nearest_distances")

for(i in 1:length(removable_vars)) {  # Only remove from removable_vars
  cat("Testing removal of variables, step", i, "\n")
  
  removal_mse <- numeric(length(removable_vars))
  removal_rsq <- numeric(length(removable_vars))
  
  for(j in seq_along(removable_vars)) {
    test_predictors <- setdiff(current_predictors, removable_vars[j])
    
    test_formula <- as.formula(paste("mean_Antall ~", paste(test_predictors, collapse = " + ")))
    set.seed(123 + i + j)
    test_model <- try({
      grf(
        test_formula,
        dframe = train_data,
        bw = 10,
        kernel = "adaptive",
        coords = coords,
        geo.weighted = FALSE
      )
    }, silent = TRUE)
    
    if(!inherits(test_model, "try-error")) {
      test_predictions <- try({
        predict.grf(
          test_model,
          new.data = train_data,
          x.var.name = "X",
          y.var.name = "Y",
          local.w = 1,
          global.w = 0
        )
      }, silent = TRUE)
      
      if(!inherits(test_predictions, "try-error")) {
        removal_mse[j] <- mean((train_data$mean_Antall - test_predictions)^2)
        removal_rsq[j] <- 1 - sum((train_data$mean_Antall - test_predictions)^2) / 
          sum((train_data$mean_Antall - mean(train_data$mean_Antall))^2)
      } else {
        removal_mse[j] <- Inf
        removal_rsq[j] <- -Inf
      }
    } else {
      removal_mse[j] <- Inf
      removal_rsq[j] <- -Inf
    }
  }
  
  # Remove the variable whose removal leads to the smallest increase in MSE
  best_removal_index <- which.min(removal_mse)
  removed_var <- removable_vars[best_removal_index]
  
  current_predictors <- setdiff(current_predictors, removed_var)
  removable_vars <- setdiff(removable_vars, removed_var)
  
  new_formula <- as.formula(paste("mean_Antall ~", paste(current_predictors, collapse = " + ")))
  set.seed(123 + i)
  new_model <- grf(
    new_formula,
    dframe = train_data,
    bw = 10,
    kernel = "adaptive",
    coords = coords,
    geo.weighted = FALSE
  )
  
  model_list[[i + 1]] <- new_model
  new_predictions <- predict.grf(
    new_model,
    new.data = train_data,
    x.var.name = "X",
    y.var.name = "Y",
    local.w = 1,
    global.w = 0
  )
  
  new_mse <- mean((train_data$mean_Antall - new_predictions)^2)
  new_rsq <- 1 - sum((train_data$mean_Antall - new_predictions)^2) / 
    sum((train_data$mean_Antall - mean(train_data$mean_Antall))^2)
  
  performance_metrics[i + 1, ] <- list(
    variables_removed = removed_var,
    remaining_vars = paste(current_predictors, collapse = ", "),
    mse = new_mse,
    rsq = new_rsq
  )
}

# Calculate relative change in MSE
performance_metrics$mse_change <- c(0, diff(performance_metrics$mse))
performance_metrics$relative_mse_change <- c(0, diff(performance_metrics$mse) / performance_metrics$mse[-nrow(performance_metrics)])

# Print results
print("Model Selection Results:")
print(performance_metrics)

# Add a step index
performance_metrics$step <- seq_len(nrow(performance_metrics)) - 1

# For x-axis labels, use the variable removed at each step (first is "none")
performance_metrics$label <- performance_metrics$variables_removed

# Define pretty variable labels (reuse or adjust as needed)
var_labels <- c(
  "DEM25Norge" = "Depth",
  "curv500"    = "Curvature",
  "bedpar"     = "Bed PAR",
  "slope"      = "Slope",
  "swm"        = "Wave Exposure",
  "wspd90"     = "Current Speed",
  "nearest_distances" = "Nearest Distance",
  "none"       = "None"
)
performance_metrics$variables_removed <- tolower(performance_metrics$variables_removed)
var_labels["none"] <- "None"
var_labels["dem25norge"] <- "Depth"

performance_long_grf <- performance_metrics %>%
  dplyr::select(label, mse, rsq, step) %>%
  tidyr::pivot_longer(cols = c(mse, rsq), names_to = "metric", values_to = "value")

performance_long_grf$label_pretty <- var_labels[as.character(performance_long_grf$label)]

performance_long_grf <- performance_long_grf %>%
  dplyr::mutate(
    metric_pretty = dplyr::case_when(
      metric == "mse" ~ "MSE",
      metric == "rsq" ~ "R^2",
      TRUE ~ metric
    )
  )


# instead of using relative_mse_change, we use maximum R^2 (least negative, closest to 0)
optimal_index <- which.max(performance_metrics$rsq)

plot_data_grf <- performance_long_grf %>%
  dplyr::filter(step <= optimal_index) %>%
  dplyr::filter(!is.na(label_pretty))

pretty_levels <- plot_data_grf$label_pretty[!duplicated(plot_data_grf$label_pretty)]
plot_data_grf$label_pretty <- factor(plot_data_grf$label_pretty, levels = pretty_levels)
optimal_label <- tail(plot_data_grf$label_pretty, 1)

model_selection_grf <- ggplot(plot_data_grf, aes(x = label_pretty, y = value, group = metric_pretty, color = metric_pretty)) +
  geom_line() +
  geom_point() +
  facet_wrap(
    ~metric_pretty, scales = "free_y", ncol = 1,
    labeller = label_parsed
  ) +
  geom_vline(xintercept = which(levels(plot_data_grf$label_pretty) == optimal_label), linetype = "dashed", color = "black") +
  labs(
    x = "",
    y = "",
    title = "B) GRF"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )




# k-fold CV
set.seed(123)

# Define number of simulations and folds
num_simulations <- 200
k <- 5  # Number of folds

# Initialize lists to store results
all_rmse_values <- vector("list", num_simulations)
all_spearman_rho <- vector("list", num_simulations)
all_oob_errors <- vector("list", num_simulations)
all_mean_error_values <- vector("list", num_simulations)
all_std_values <- vector("list", num_simulations)
all_crmse_values <- vector("list", num_simulations)
all_nsd_values <- vector("list", num_simulations)
all_obs_pred <- data.frame(observed = numeric(), predicted = numeric())

# Pre-generate all fold assignments
cat("Generating fold assignments...\n")
all_folds <- lapply(1:num_simulations, function(sim) {
  set.seed(123 + sim)
  createFolds(model_data$mean_Antall, k = k, list = TRUE)
})

# Run 200 simulations
for (sim in 1:num_simulations) {
  cat("???? Running Simulation", sim, "\n")
  
  # Use pre-generated folds
  folds <- all_folds[[sim]]
  
  # Initialize vectors to store results for this simulation
  fold_rmse <- numeric(k)
  fold_spearman_rho <- numeric(k)
  fold_oob_errors <- numeric(k)
  fold_mean_error <- numeric(k)
  fold_std <- numeric(k)
  fold_crmse <- numeric(k)
  fold_nsd <- numeric(k)
  
  # Run k-fold CV for this simulation
  for (fold_index in 1:k) {
    cat("  ???? Processing Fold", fold_index, "\n")
    
    # Set reproducible seed for this specific fold
    set.seed(123 + sim*1000 + fold_index)
    
    # Split data into training and validation
    train_data <- model_data[-folds[[fold_index]], ]
    valid_data <- model_data[folds[[fold_index]], ]
    
    # Get coordinates for training and validation
    train_coords <- coordinates(train_data)
    
    # Train the GRF model
    grf_fold <- grf(
      mean_Antall ~ DEM25Norge + curv500 + wspd90 + slope + swm + bedpar + nearest_distances,
      dframe = train_data,
      bw = 10,
      kernel = "adaptive",
      coords = train_coords,
      geo.weighted = FALSE,
      mtry = 2,
      ntree = 600
    )
    
    # Now you can call predict.grf with the distance matrix
    pred_density <- predict.grf(
      grf_fold,
      valid_data,
      x.var.name = "X",
      y.var.name = "Y",
      local.w = 1,
      global.w = 0
    )
    
    all_obs_pred <- rbind(
      all_obs_pred,
      data.frame(
        observed = valid_data$mean_Antall,
        predicted = pred_density
      )
    )
    
    # Ensure predictions are numeric
    if (!is.numeric(pred_density)) {
      cat("?????? Warning: Predictions are not numeric in fold", fold_index, "\n")
      next
    }
    
    # Ensure no missing values
    if (any(is.na(pred_density))) {
      cat("?????? Warning: Missing values found in predictions for fold", fold_index, "\n")
      next
    }
    
    # Calculate RMSE
    fold_rmse[fold_index] <- sqrt(mean((pred_density - valid_data$mean_Antall)^2, na.rm = TRUE))
    
    # Calculate Centered RMSE (CRMSE)
    mean_obs <- mean(valid_data$mean_Antall)
    mean_pred <- mean(pred_density)
    fold_crmse[fold_index] <- sqrt(mean(((valid_data$mean_Antall - mean_obs) - (pred_density - mean_pred))^2, na.rm = TRUE))
    
    # Calculate OOB error (Using the GRF model's out-of-bag predictions)
    fold_oob_errors[fold_index] <- mean((valid_data$mean_Antall - pred_density)^2, na.rm = TRUE)
    
    # Calculate Spearman's rho
    fold_spearman_rho[fold_index] <- cor(pred_density, valid_data$mean_Antall, method = "spearman", use = "complete.obs")
    
    # Calculate Mean Error
    fold_mean_error[fold_index] <- mean(pred_density - valid_data$mean_Antall)
    
    # Calculate Standard Deviation
    fold_std[fold_index] <- sd(pred_density)
    
    # Calculate Normalized Standard Deviation (NSD)
    fold_nsd[fold_index] <- fold_std[fold_index] / mean(pred_density)
    
    cat("  ??? Fold", fold_index, "completed | RMSE:", fold_rmse[fold_index], "| Spearman's rho:", fold_spearman_rho[fold_index], "\n")
  }
  
  # Store simulation results
  all_rmse_values[[sim]] <- fold_rmse
  all_spearman_rho[[sim]] <- fold_spearman_rho
  all_oob_errors[[sim]] <- fold_oob_errors
  all_mean_error_values[[sim]] <- fold_mean_error
  all_std_values[[sim]] <- fold_std
  all_crmse_values[[sim]] <- fold_crmse
  all_nsd_values[[sim]] <- fold_nsd
  
  cat("??? Simulation", sim, "completed\n")
}

# Compute overall mean metrics across all simulations
mean_rmse <- mean(unlist(all_rmse_values), na.rm = TRUE)
mean_spearman_rho <- mean(unlist(all_spearman_rho), na.rm = TRUE)
mean_oob_error <- mean(unlist(all_oob_errors), na.rm = TRUE)
mean_mean_error <- mean(unlist(all_mean_error_values), na.rm = TRUE)
mean_std <- mean(unlist(all_std_values), na.rm = TRUE)
mean_crmse <- mean(unlist(all_crmse_values), na.rm = TRUE)
mean_nsd <- mean(unlist(all_nsd_values), na.rm = TRUE)

# Output final results
cat("Final Results:\n")
cat("Average RMSE across all simulations:", mean_rmse, "\n")
cat("Average Spearman's rho across all simulations:", mean_spearman_rho, "\n")
cat("Average OOB error across all simulations:", mean_oob_error, "\n")
cat("Average Mean Error across all simulations:", mean_mean_error, "\n")
cat("Average Standard Deviation across all simulations:", mean_std, "\n")
cat("Average CRMSE across all simulations:", mean_crmse, "\n")
cat("Average Normalized Standard Deviation across all simulations:", mean_nsd, "\n")

grf <- data.frame(
  rmse = mean_rmse,  
  crmse = mean_crmse,  
  spear = mean_spearman_rho,
  me = mean_mean_error,
  std = mean_std,
  nstd = mean_nsd,
  model = "GRF"
)


summary_df_grf <- all_obs_pred %>%
  group_by(observed) %>%
  summarise(
    mean_predicted = mean(predicted, na.rm = TRUE),
    median_predicted = median(predicted, na.rm = TRUE),
    n = n()
  ) %>%
  ungroup()

Figure_4B <- ggplot(summary_df_grf, aes(x = observed, y = mean_predicted)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x = "",
    y = "",
    title = "B) GRF"
  ) +
  theme_classic() +
  scale_x_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 20)) +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 18))







# saving Figure 4, observed vs predicted
Figure_4 <-ggarrange(Figure_4A, Figure_4B, Figure_4C, Figure_4D, nrow = 2, ncol = 2)

ggsave("Figure_4.png", Figure_4, width = 10, height = 8, dpi = 300)


# model selection composite figure
Supplementary_Figure_5 <- ggarrange(model_selection_rfgls, model_selection_grf,
                                    model_selection_rfsp, model_selection_srf, nrow = 2, ncol = 2)

ggsave("Supplementary_Figure_5.png", Supplementary_Figure_5, width = 12, height = 10, dpi = 300)




# Predicting across environmental / habitat raster layer, using best performing model (SRF)
set.seed(123)

final_rf_srf <- randomForest(
  mean_Antall ~ DEM25Norge + X + Y,
  data = model_data,
  mtry = 1,
  ntree = 600,
  maxnodes = 45,
  importance = TRUE
)

final_rf_srf



# Plot OOB error vs. Number of Trees
oob_df <- data.frame(
  Trees = seq_along(final_rf_srf$mse),
  OOB_Error = final_rf_srf$mse
)

Supplementary_Figure_6A <- ggplot(oob_df, aes(x = Trees, y = OOB_Error)) +
  geom_line(color = "blue", size = 1) +
  labs(
    x = "Number of Trees",
    y = "OOB Error (MSE)",
    title = "A"
  ) +
  theme_classic() +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 20))


# Variable Importance
varImpPlot(final_rf_srf)
var_imp <- final_rf_srf$importance
print(var_imp)

# Convert to data frame for ggplot
var_imp_df <- as.data.frame(var_imp)
var_imp_df$Variable <- rownames(var_imp_df)

# Change 'DEM25Norge' to 'Depth' in the Variable column
var_imp_df$Variable[var_imp_df$Variable == "DEM25Norge"] <- "Depth"

Supplementary_Figure_6B <- ggplot(var_imp_df, aes(x = reorder(Variable, `%IncMSE`), y = `%IncMSE`)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "",
    y = "% Increase in MSE",
    title = "B"
  ) +
  theme_classic() +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 20))



# Load raster
env_stack_cropped_final <- rast("Raster_layer_final_Troms_Finnmark_new.tif")

# Define a function for prediction
rf_predict_function <- function(model, data) {
  as.numeric(predict(model, newdata = data))
}


# Prediction on full model
set.seed(123)

final_rf_srf_full <- randomForest(
  mean_Antall ~ DEM25Norge + wspd90 + slope + swm + bedpar + curv500 + X + Y,
  data = model_data,
  mtry = 1,
  ntree = 600,
  maxnodes = 45,
  importance = TRUE
)


# Plot OOB error vs. Number of Trees
oob_df <- data.frame(
  Trees = seq_along(final_rf_srf_full$mse),
  OOB_Error = final_rf_srf_full$mse
)

Supplementary_Figure_6C <- ggplot(oob_df, aes(x = Trees, y = OOB_Error)) +
  geom_line(color = "blue", size = 1) +
  labs(
    x = "Number of Trees",
    y = "OOB Error (MSE)",
    title = "C"
  ) +
  theme_classic() +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 20))


# Variable Importance
varImpPlot(final_rf_srf_full)
var_imp <- final_rf_srf_full$importance
print(var_imp)

# Convert to data frame for ggplot
var_imp_df <- as.data.frame(var_imp)
var_imp_df$Variable <- rownames(var_imp_df)

# Change 'DEM25Norge' to 'Depth' in the Variable column
var_imp_df$Variable[var_imp_df$Variable == "DEM25Norge"] <- "Depth"
var_imp_df$Variable[var_imp_df$Variable == "curv500"] <- "Curvature"
var_imp_df$Variable[var_imp_df$Variable == "bedpar"] <- "Bed PAR"
var_imp_df$Variable[var_imp_df$Variable == "slope"] <- "Slope"
var_imp_df$Variable[var_imp_df$Variable == "swm"] <- "Wave Exposure"
var_imp_df$Variable[var_imp_df$Variable == "wspd90"] <- "Current Speed"


Supplementary_Figure_6D <- ggplot(var_imp_df, aes(x = reorder(Variable, `%IncMSE`), y = `%IncMSE`)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "",
    y = "% Increase in MSE",
    title = "D"
  ) +
  theme_classic() +
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 18),
        title = element_text(size = 20))

Supplementary_Figure_6 <-ggarrange(Supplementary_Figure_6A, Supplementary_Figure_6B,
                                   Supplementary_Figure_6C, Supplementary_Figure_6D,
                                   nrow = 2, ncol = 2, align = c("h"))

ggsave("Supplementary_Figure_6_new.png", Supplementary_Figure_6, width = 12, height = 8, dpi = 300)



# Apply the function to the raster
predicted_raster_SRF_full <- terra::predict(env_stack_cropped_final, final_rf_srf_full, fun = rf_predict_function)
plot(predicted_raster_SRF_full)


names(predicted_raster_SRF_full) <- "predicted_density"
writeRaster(predicted_raster_SRF_full, "Lavin_et_al_MEPS_S_droebachiensis_density_RF.tif", overwrite = TRUE)
