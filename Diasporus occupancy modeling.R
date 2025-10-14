#==============================================================================
# OCCUPANCY MODELING AND RELATIVE IMPORTANCE ANALYSIS FOR NEOTROPICAL FROGS
#==============================================================================
#
# This script performs single-season occupancy modeling for Diasporus diastema
# to evaluate environmental and sampling covariates affecting detection and 
# occupancy probabilities. The analysis follows the single-species, single-season 
# occupancy modeling framework of MacKenzie et al. (2002).
#
# Species: Diasporus diastema
# Study System: Tropical montane forest, Ecuadorian Andes
#
# Covariates:
# - Detection: temperature, humidity, lunar cycle
# - Occupancy: tree diameter (DBH), tree richness, tree abundance
#
# Analysis includes:
# 1. Data preparation and correlation analysis
# 2. Model selection using AIC
# 3. Prediction plots with back-transformed scales
# 4. Relative importance of covariates
#
#==============================================================================

# Load required libraries for ecological analysis
library(tidyverse)      # Data manipulation and visualization
library(readxl)         # Excel file reading
library(unmarked)       # Occupancy modeling framework
library(patchwork)      # Plot arrangement and composition
library(showtext)       # Custom fonts for publication-quality figures
library(corrplot)       # Correlation matrix visualization
library(conflicted)     # Conflict resolution for function names
library(correlation)    # Advanced correlation analysis
library(ggcorrplot)     # ggplot2-based correlation plots

# Resolve common function conflicts in ecological analysis
conflicts_prefer(
  dplyr::filter,    # Prefer dplyr filter over stats
  dplyr::lag,       # Prefer dplyr lag over stats
  dplyr::select,    # Prefer dplyr select over MASS
  dplyr::mutate,    # Ensure dplyr mutate is used
  dplyr::arrange,   # Ensure dplyr arrange is used
  dplyr::summarize  # Ensure dplyr summarize is used
)

# Configure publication-quality typography
showtext_auto()
font_add_google("Lato", "lato")

#==============================================================================
# DATA IMPORT AND PREPARATION
#==============================================================================

# Read ecological survey data from Excel file
file_path <- "C:/Users/Victor Acosta/Desktop/ecologyandevolution/especies_modelos_RM.xlsx"
data <- read_excel(file_path)

#-------------------------------------------------------------------------------
# FUNCTION: PREPARE UNMARKED DATA FOR SINGLE-SPECIES OCCUPANCY ANALYSIS
#
# This function formats detection/non-detection data into the unmarked framework
# for occupancy modeling. It handles scaling of continuous covariates and
# preserves original values for back-transformation of predictions.
#
# Parameters:
#   species_name: Character string of target species name
#
# Returns:
#   List containing:
#     - umf: unmarkedFrame for occupancy modeling
#     - original_values: Means and SDs for back-transformation
#-------------------------------------------------------------------------------

prepare_species_data <- function(species_name) {
  # Filter data for focal species
  species_data <- data %>% filter(especie == species_name)
  
  # Store original values before scaling for ecological interpretation
  original_values <- list()
  
  # Extract detection history (oc1 to oc10) - binary detection matrix
  y <- species_data %>% 
    select(starts_with("oc")) %>% 
    as.matrix()
  
  # Extract and clean site covariates (habitat characteristics)
  siteCovs <- species_data %>%
    select(area, dap, tree_rich, tree_abu) %>%
    mutate(across(c(dap, tree_rich, tree_abu), ~ as.numeric(gsub(",", ".", .x))))
  
  # Extract and scale observation covariates (environmental conditions during surveys)
  temp_data <- species_data %>% 
    select(starts_with("temp")) %>% 
    mutate(across(everything(), ~as.numeric(gsub(",", ".", .)))) %>%
    as.matrix()
  
  hum_data <- species_data %>% 
    select(starts_with("hum")) %>% 
    mutate(across(everything(), ~as.numeric(gsub(",", ".", .)))) %>%
    as.matrix()
  
  moon_data <- species_data %>% 
    select(starts_with("moon")) %>% 
    mutate(across(everything(), ~as.numeric(gsub(",", ".", .)))) %>%
    as.matrix()
  
  # Store original ecological values for meaningful interpretation
  original_values$temp <- c(mean = mean(temp_data, na.rm = TRUE), 
                            sd = sd(temp_data, na.rm = TRUE))
  original_values$hum <- c(mean = mean(hum_data, na.rm = TRUE), 
                           sd = sd(hum_data, na.rm = TRUE))
  original_values$moon <- c(mean = mean(moon_data, na.rm = TRUE), 
                            sd = sd(moon_data, na.rm = TRUE))
  original_values$dap <- c(mean = mean(siteCovs$dap, na.rm = TRUE), 
                           sd = sd(siteCovs$dap, na.rm = TRUE))
  
  obsCovs <- list(temp = temp_data, hum = hum_data, moon = moon_data)
  
  # Create unmarked frame for occupancy analysis
  umf <- unmarkedFrameOccu(y = y, siteCovs = siteCovs, obsCovs = obsCovs)
  
  # Scale covariates for model convergence and comparison
  umf@siteCovs$dap <- scale(umf@siteCovs$dap)
  umf@siteCovs$tree_rich <- scale(umf@siteCovs$tree_rich)
  umf@siteCovs$tree_abu <- scale(umf@siteCovs$tree_abu)
  
  umf@obsCovs$temp <- scale(umf@obsCovs$temp)
  umf@obsCovs$hum <- scale(umf@obsCovs$hum)
  umf@obsCovs$moon <- scale(umf@obsCovs$moon)
  
  return(list(umf = umf, original_values = original_values))
}

#==============================================================================
# CORRELATION ANALYSIS AMONG ECOLOGICAL COVARIATES
#==============================================================================

#-------------------------------------------------------------------------------
# FUNCTION: CORRELATION ANALYSIS FOR MULTICOLLINEARITY ASSESSMENT
#
# Evaluates pairwise correlations among environmental covariates to identify
# potential multicollinearity issues before occupancy modeling. High correlations
# (>0.7) may require careful model selection to avoid overparameterization.
#
# Parameters:
#   species_name: Character string of target species name
#
# Returns:
#   List containing correlation matrix and complete cases data
#-------------------------------------------------------------------------------

correlation_analysis <- function(species_name) {
  # Get the species data
  species_data <- data %>% 
    filter(especie == species_name) %>%
    mutate(across(c(dap, tree_rich, tree_abu), ~ as.numeric(gsub(",", ".", .x))))
  
  # Select site-level habitat covariates
  site_covs <- species_data %>%
    select(dap, tree_rich, tree_abu)
  
  # Calculate mean values for observation covariates across surveys
  obs_covs <- species_data %>%
    rowwise() %>%
    mutate(
      temp_mean = mean(c_across(starts_with("temp")), na.rm = TRUE),
      hum_mean = mean(c_across(starts_with("hum")), na.rm = TRUE),
      moon_mean = mean(c_across(starts_with("moon")), na.rm = TRUE)
    ) %>%
    ungroup() %>%
    select(temp_mean, hum_mean, moon_mean) %>%
    mutate(across(everything(), ~ as.numeric(gsub(",", ".", .))))
  
  # Combine all covariates for correlation assessment
  all_covs <- bind_cols(site_covs, obs_covs)
  
  # Remove any rows with missing values for correlation analysis
  all_covs_complete <- all_covs %>% filter(complete.cases(.))
  
  # Run correlation analysis using robust methods
  cor_results <- correlation::correlation(all_covs_complete)
  
  return(list(
    correlation_matrix = cor_results,
    data = all_covs_complete
  ))
}

# Execute correlation analysis for Diasporus diastema
cat("=== CORRELATION ANALYSIS - Diasporus diastema ===\n")
cor_diastema <- correlation_analysis("diastema")
print(cor_diastema$correlation_matrix)

#-------------------------------------------------------------------------------
# FUNCTION: CREATE CORRELATION VISUALIZATION FOR PUBLICATION
#
# Generates correlation matrices using hierarchical clustering to visualize
# relationships among ecological covariates. Helps identify correlated variable
# groups that may affect model selection.
#
# Parameters:
#   cor_data: Output from correlation_analysis function
#   species_name: Character string for plot title
#-------------------------------------------------------------------------------

create_correlation_plot <- function(cor_data, species_name) {
  # Extract correlation matrix from the ecological data
  corr_matrix <- cor(cor_data$data, use = "complete.obs")
  
  # Create meaningful ecological variable names for visualization
  colnames(corr_matrix) <- rownames(corr_matrix) <- c(
    "DAP", "Tree Richness", "Tree Abundance", 
    "Temperature", "Humidity", "Moon"
  )
  
  # Create correlation plot using hierarchical clustering
  corrplot(corr_matrix,
           method = "color",
           type = "lower",
           order = "hclust",
           tl.col = "black",
           tl.srt = 45,
           title = paste("Variable Correlations -", species_name),
           mar = c(0, 0, 2, 0))
}

# Generate correlation plot for Diasporus diastema
create_correlation_plot(cor_diastema, "Diasporus diastema")

# Alternative ggplot2 version for publication flexibility
create_correlation_plot_gg <- function(cor_data, species_name) {
  corr_matrix <- cor(cor_data$data, use = "complete.obs")
  
  colnames(corr_matrix) <- rownames(corr_matrix) <- c(
    "DAP", "Tree Richness", "Tree Abundance", 
    "Temperature", "Humidity", "Moon"
  )
  
  ggcorrplot(corr_matrix,
             method = "circle",
             type = "lower",
             lab = TRUE,
             lab_size = 3,
             colors = c("#6D9EC1", "white", "#E46726"),
             title = paste("Variable Correlations -", species_name)) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1))
}

# Create and save ggplot2-style correlation plot
cor_plot_diastema <- create_correlation_plot_gg(cor_diastema, "Diasporus diastema")
print(cor_plot_diastema)

# Save correlation plot for publication
ggsave("correlation_diastema.png", cor_plot_diastema, width = 8, height = 6, dpi = 300)

#==============================================================================
# OCCUPANCY MODEL IMPLEMENTATION AND SELECTION
#==============================================================================

# Prepare unmarked data for Diasporus diastema
diastema_data <- prepare_species_data("diastema")
d <- diastema_data$umf

# Store original values for ecological interpretation of predictions
diastema_original <- diastema_data$original_values

#-------------------------------------------------------------------------------
# FUNCTION: AUTOMATED MODEL SELECTION USING AIC FRAMEWORK
#
# Implements a comprehensive model selection approach by fitting all combinations
# of detection and occupancy covariates. Uses Akaike Information Criterion (AIC)
# for model comparison and ranks models by parsimony and fit.
#
# Parameters:
#   umf: unmarkedFrame for occupancy modeling
#   max_models: Optional limit on number of top models to return
#
# Returns:
#   List containing ranked model results and fitted model objects
#-------------------------------------------------------------------------------

model_selection_unmarked <- function(umf, max_models = NULL) {
  
  # Define all biologically plausible combinations of covariates
  det_forms <- c(
    "~1", "~temp", "~hum", "~moon",
    "~temp + hum", "~temp + moon", "~hum + moon", 
    "~temp + hum + moon"
  )
  
  occ_forms <- c(
    "~1", "~dap", "~tree_rich", "~tree_abu",
    "~dap + tree_rich", "~dap + tree_abu", "~tree_rich + tree_abu",
    "~dap + tree_rich + tree_abu"
  )
  
  # Fit all models and store results
  results <- list()
  aic_values <- c()
  formulas <- c()
  k_values <- c()  # Number of parameters for AIC calculation
  
  cat("Fitting", length(det_forms) * length(occ_forms), "model combinations...\n")
  
  model_count <- 0
  for(i in 1:length(det_forms)) {
    for(j in 1:length(occ_forms)) {
      formula_str <- paste(det_forms[i], occ_forms[j], sep = " ")
      model_count <- model_count + 1
      
      cat("Model", model_count, "of", length(det_forms) * length(occ_forms), ":", formula_str)
      
      tryCatch({
        mod <- occu(as.formula(formula_str), data = umf)
        
        # Extract AIC using unmarked's method
        aic_val <- mod@AIC
        
        results[[formula_str]] <- mod
        aic_values <- c(aic_values, aic_val)
        formulas <- c(formulas, formula_str)
        k_values <- c(k_values, length(coef(mod)))  # Store number of parameters
        
        cat(" - AIC:", round(aic_val, 2), "\n")
        
      }, error = function(e) {
        cat(" - ERROR:", e$message, "\n")
      })
    }
  }
  
  # Create results dataframe using base R for reliability
  if (length(aic_values) > 0) {
    model_results <- data.frame(
      formula = formulas,
      k = k_values,
      AIC = aic_values,
      stringsAsFactors = FALSE
    )
    
    # Order by AIC (lowest AIC indicates best model)
    model_results <- model_results[order(model_results$AIC), ]
    
    # Calculate delta AIC and Akaike weights for model comparison
    model_results$delta_AIC <- model_results$AIC - min(model_results$AIC)
    model_results$weight <- exp(-0.5 * model_results$delta_AIC) / sum(exp(-0.5 * model_results$delta_AIC))
    model_results$CumW <- cumsum(model_results$weight)
    
    # Reset row names for clean output
    rownames(model_results) <- NULL
    
  } else {
    stop("No models were successfully fitted. Check your data and formulas.")
  }
  
  # Limit to top models if specified
  if(!is.null(max_models)) {
    model_results <- model_results[1:min(max_models, nrow(model_results)), ]
  }
  
  return(list(
    results = model_results,
    models = results
  ))
}

# Execute model selection for Diasporus diastema
cat("=== RUNNING MODEL SELECTION FOR Diasporus diastema ===\n")
selection_diastema <- model_selection_unmarked(d)

# Extract best model using AIC criterion
if (nrow(selection_diastema$results) > 0) {
  best_formula_diastema <- selection_diastema$results$formula[1]
  best_diastema <- selection_diastema$models[[best_formula_diastema]]
  cat("Best model for Diasporus diastema:", best_formula_diastema, "\n")
  cat("AIC:", round(best_diastema@AIC, 2), "\n")
} else {
  stop("No successful models for Diasporus diastema")
}

# Display top models
cat("\n=== TOP MODELS FOR Diasporus diastema ===\n")
print(head(selection_diastema$results, 10))

#-------------------------------------------------------------------------------
# FUNCTION: CREATE PREDICTION PLOTS WITH ECOLOGICAL SCALES
#
# Generates partial dependence plots showing how detection and occupancy
# probabilities vary with environmental covariates. Back-transforms scaled
# covariates to original ecological units for meaningful interpretation.
# Only creates plots for covariates that are actually in the best model.
#
# Parameters:
#   best_model: Top-ranked occupancy model from AIC selection
#   best_formula: Formula of the best model
#   umf: unmarkedFrame used for modeling
#   original_values: Means and SDs for back-transformation
#   species_name: Character string for plot labeling
#
# Returns:
#   List of ggplot objects showing covariate effects
#-------------------------------------------------------------------------------

create_prediction_plots_original_scale <- function(best_model, best_formula, umf, original_values, species_name) {
  
  plots_list <- list()
  
  # TEMPERATURE EFFECT ON DETECTION PROBABILITY
  if(grepl("temp", best_formula)) {
    # Convert scaled ranges back to original ecological scales
    temp_range_scaled <- seq(min(umf@obsCovs$temp, na.rm = TRUE), 
                             max(umf@obsCovs$temp, na.rm = TRUE), 
                             length.out = 100)
    temp_range_original <- temp_range_scaled * original_values$temp["sd"] + original_values$temp["mean"]
    
    new_data_temp <- data.frame(
      temp = temp_range_scaled,
      moon = ifelse(grepl("moon", best_formula), mean(umf@obsCovs$moon, na.rm = TRUE), 0)
    )
    
    pred_temp <- predict(best_model, type = 'det', newdata = new_data_temp, appendData = TRUE)
    pred_temp$temp_original <- temp_range_original
    
    p_temp <- ggplot(pred_temp, aes(temp_original, Predicted)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#D95F02", alpha = 0.3) +
      geom_line(color = "#D95F02", linewidth = 1.5) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(
        x = "Temperature (°C)",
        y = "Detection Probability",
        title = expression(paste(italic("Diasporus diastema"), ": Temperature Effect"))
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 10)),
        axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["temperature"]] <- p_temp
  }
  
  # LUNAR CYCLE EFFECT ON DETECTION PROBABILITY
  if(grepl("moon", best_formula)) {
    # Convert scaled ranges back to original ecological scales
    moon_range_scaled <- seq(min(umf@obsCovs$moon, na.rm = TRUE), 
                             max(umf@obsCovs$moon, na.rm = TRUE), 
                             length.out = 100)
    moon_range_original <- moon_range_scaled * original_values$moon["sd"] + original_values$moon["mean"]
    
    new_data_moon <- data.frame(
      temp = ifelse(grepl("temp", best_formula), mean(umf@obsCovs$temp, na.rm = TRUE), 0),
      moon = moon_range_scaled
    )
    
    pred_moon <- predict(best_model, type = 'det', newdata = new_data_moon, appendData = TRUE)
    pred_moon$moon_original <- moon_range_original
    
    # Create ecologically meaningful moon phase labels (using your original labels)
    moon_breaks <- seq(min(pred_moon$moon_original), max(pred_moon$moon_original), length.out = 5)
    moon_labels <- c("New Moon", "First Quarter", "Waxing Gibbous", "Waning Gibbous", "Full Moon")
    
    p_moon <- ggplot(pred_moon, aes(moon_original, Predicted)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#7570B3", alpha = 0.3) +
      geom_line(color = "#7570B3", linewidth = 1.5) +
      scale_y_continuous(limits = c(0, 1)) +
      scale_x_continuous(
        name = "Moon Phase",
        breaks = moon_breaks,
        labels = moon_labels
      ) +
      labs(
        y = "Detection Probability",
        title = expression(paste(italic("Diasporus diastema"), ": Lunar Cycle Effect"))
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 10)),
        axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 11, color = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["moon"]] <- p_moon
  }
  
  return(plots_list)
}

# Generate ecological prediction plots for Diasporus diastema
diastema_plots <- create_prediction_plots_original_scale(best_diastema, best_formula_diastema, d, diastema_original, "Diasporus diastema")

# Display all generated plots
cat("\n=== GENERATED PLOTS FOR Diasporus diastema ===\n")
for(plot_name in names(diastema_plots)) {
  cat("Displaying:", plot_name, "\n")
  print(diastema_plots[[plot_name]])
}

# Save individual species plots for publication
for(plot_name in names(diastema_plots)) {
  filename <- paste0("diastema_", plot_name, ".png")
  ggsave(filename, diastema_plots[[plot_name]], width = 10, height = 8, dpi = 300, bg = "white")
  cat("Saved:", filename, "\n")
}

#==============================================================================
# RELATIVE IMPORTANCE ANALYSIS
#==============================================================================

#-------------------------------------------------------------------------------
# FUNCTION: CALCULATE RELATIVE IMPORTANCE OF ECOLOGICAL COVARIATES
#
# Computes relative importance values by summing Akaike weights across all
# models containing each covariate. Provides inference about which ecological
# factors most strongly influence occupancy and detection.
#
# Parameters:
#   selection_results: Output from model_selection_unmarked function
#
# Returns:
#   Dataframe with covariates ranked by relative importance
#-------------------------------------------------------------------------------

calculate_relative_importance <- function(selection_results) {
  # Extract model results
  model_results <- selection_results$results
  
  # Define all ecological covariates considered
  all_covariates <- c("temp", "hum", "moon", "dap", "tree_rich", "tree_abu")
  
  # Calculate importance for each covariate
  importance_list <- list()
  
  for(covariate in all_covariates) {
    # Find models that contain this covariate
    if(covariate %in% c("temp", "hum", "moon")) {
      # Detection covariates
      models_with_covariate <- grepl(covariate, model_results$formula)
    } else {
      # Occupancy covariates
      models_with_covariate <- grepl(covariate, model_results$formula)
    }
    
    # Sum Akaike weights of models containing this covariate
    total_weight <- sum(model_results$weight[models_with_covariate])
    
    importance_list[[covariate]] <- data.frame(
      covariate = covariate,
      importance = total_weight
    )
  }
  
  # Combine all importance values and rank by importance
  importance_df <- bind_rows(importance_list) %>%
    arrange(desc(importance))
  
  return(importance_df)
}

# Calculate relative importance for Diasporus diastema
importance_diastema <- calculate_relative_importance(selection_diastema)

cat("\n=== RELATIVE IMPORTANCE FOR Diasporus diastema ===\n")
print(importance_diastema)

#-------------------------------------------------------------------------------
# FUNCTION: INDIVIDUAL SPECIES RELATIVE IMPORTANCE PLOTS
#
# Creates separate relative importance plots with consistent color scheme
# for individual species assessment.
#
# Parameters:
#   importance_df: Importance data for a single species
#   species_name: Character string for plot title
#-------------------------------------------------------------------------------

create_single_relimp_plot <- function(importance_df, species_name) {
  # Use consistent ecological color scheme
  colors <- c("temp" = "#D95F02", "hum" = "#1B9E77", "moon" = "#7570B3",
              "dap" = "#E7298A", "tree_rich" = "#66A61E", "tree_abu" = "#E6AB02")
  
  # Create meaningful ecological labels
  pretty_labels <- c(
    "temp" = "Temperature", 
    "hum" = "Humidity", 
    "moon" = "Lunar cycle",
    "dap" = "Tree diameter (DBH)",
    "tree_rich" = "Tree richness", 
    "tree_abu" = "Tree abundance"
  )
  
  importance_df <- importance_df %>%
    mutate(label = pretty_labels[covariate])
  
  ggplot(importance_df, aes(x = importance, y = reorder(label, importance))) +
    geom_col(aes(fill = covariate), width = 0.7, alpha = 0.8) +
    geom_text(aes(label = sprintf("%.2f", importance)), 
              hjust = -0.2, size = 5, color = "black") +
    scale_fill_manual(values = colors) +
    scale_x_continuous(
      limits = c(0, 1.1),
      expand = expansion(mult = c(0, 0.05)),
      breaks = seq(0, 1, 0.2)
    ) +
    labs(
      x = "Relative Importance", 
      y = NULL, 
      title = species_name,
      subtitle = "Relative importance of covariates"
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "italic", hjust = 0.5, size = 18, margin = margin(b = 10)),
      plot.subtitle = element_text(hjust = 0.5, size = 14, color = "grey40", margin = margin(b = 15)),
      axis.title.x = element_text(face = "bold", size = 16, margin = margin(t = 10)),
      axis.text.y = element_text(face = "bold", size = 14, color = "black"),
      axis.text.x = element_text(size = 12),
      # Add black axis lines
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey90"),
      panel.grid.minor.x = element_blank(),
      panel.border = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    coord_cartesian(clip = "off")
}

# Create individual species relative importance plot
relimp_diastema <- create_single_relimp_plot(importance_diastema, "Diasporus diastema")

# Display and save relative importance plot
print(relimp_diastema)
ggsave("relative_importance_diastema.png", relimp_diastema, 
       width = 10, height = 8, dpi = 300, bg = "white")

#==============================================================================
# RESULTS DISPLAY AND SUMMARY
#==============================================================================

# Display all generated plots in R graphics device
cat("\n=== FINAL DISPLAY OF ALL ECOLOGICAL PLOTS ===\n")

# Display individual species prediction plots
cat("\n--- Diasporus diastema ---\n")
for(plot_name in names(diastema_plots)) {
  cat("Displaying:", plot_name, "\n")
  print(diastema_plots[[plot_name]])
}

# Display relative importance plot
cat("\n--- Relative Importance Analysis ---\n")
print(relimp_diastema)

#-------------------------------------------------------------------------------
# ECOLOGICAL ANALYSIS SUMMARY
#
# Provides concise summary of key findings for Diasporus diastema, including
# best models, AIC values, and ecological interpretation of results.
#-------------------------------------------------------------------------------

cat("\n=== ECOLOGICAL ANALYSIS SUMMARY ===\n")
cat("Diasporus diastema:\n")
cat("  Best model:", best_formula_diastema, "\n")
cat("  AIC:", round(best_diastema@AIC, 2), "\n")
cat("  Ecological drivers identified:", names(diastema_plots), "\n\n")

cat("Relative importance of covariates:\n")
for(i in 1:nrow(importance_diastema)) {
  cat("  ", importance_diastema$covariate[i], ":", round(importance_diastema$importance[i], 3), "\n")
}

cat("\nFiles generated:\n")
cat("- correlation_diastema.png\n")
for(plot_name in names(diastema_plots)) {
  cat("- diastema_", plot_name, ".png\n", sep = "")
}
cat("- relative_importance_diastema.png\n")

#-------------------------------------------------------------------------------
# FUNCTION: CREATE COMBINED FIGURE FOR DIASPORUS DIASTEMA
#
# Generates a side-by-side figure showing both temperature and moon effects
# for clean figure organization in publications.
#
# Parameters:
#   plots_list: List of ggplot objects from create_prediction_plots_original_scale
#   species_name: Character string for plot title
#-------------------------------------------------------------------------------

create_combined_diastema_figure <- function(plots_list, species_name) {
  # Check if we have both temperature and moon plots
  has_temp <- "temperature" %in% names(plots_list)
  has_moon <- "moon" %in% names(plots_list)
  
  if(has_temp && has_moon) {
    # Get the individual plots
    p_temp <- plots_list[["temperature"]]
    p_moon <- plots_list[["moon"]]
    
    # Remove individual titles since we'll have a combined title
    p_temp <- p_temp + labs(title = NULL)
    p_moon <- p_moon + labs(title = NULL)
    
    # Combine using patchwork
    combined <- p_temp + p_moon +
      plot_layout(ncol = 2) +
      plot_annotation(
        title = paste("Environmental Effects on Detection Probability -", species_name),
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
        )
      )
    
    return(combined)
  } else {
    cat("Cannot create combined figure: missing temperature or moon plot\n")
    return(NULL)
  }
}

# Create and save combined figure for Diasporus diastema
combined_diastema <- create_combined_diastema_figure(diastema_plots, "Diasporus diastema")

if(!is.null(combined_diastema)) {
  print(combined_diastema)
  ggsave("diastema_combined_effects.png", combined_diastema, 
         width = 16, height = 8, dpi = 300, bg = "white")
  cat("Saved: diastema_combined_effects.png\n")
}
cat("\n✅ OCCUPANCY MODELING ANALYSIS FOR DIASPORUS DIASTEMA COMPLETE\n")
cat("All ecological plots and analyses saved for publication.\n")