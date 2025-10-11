#==============================================================================
# OCCUPANCY MODELING AND RELATIVE IMPORTANCE ANALYSIS FOR NEOTROPICAL FROGS
#==============================================================================
#
# This script performs single-season occupancy modeling for two Pristimantis 
# frog species to evaluate environmental and sampling covariates affecting
# detection and occupancy probabilities. The analysis follows the 
# single-species, single-season occupancy modeling framework of MacKenzie et al. (2002).
#
# Species: Pristimantis caryophyllaceus and Pristimantis cruentus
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

# Execute correlation analysis for both focal species
cat("=== CORRELATION ANALYSIS - P. caryophyllaceus ===\n")
cor_ca <- correlation_analysis("caryophyllaceus")
print(cor_ca$correlation_matrix)

cat("\n=== CORRELATION ANALYSIS - P. cruentus ===\n")
cor_cru <- correlation_analysis("cruentus")
print(cor_cru$correlation_matrix)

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

# Generate correlation plots for both species
par(mfrow = c(1, 2))
create_correlation_plot(cor_ca, "P. caryophyllaceus")
create_correlation_plot(cor_cru, "P. cruentus")
par(mfrow = c(1, 1))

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

# Create and save ggplot2-style correlation plots
cor_plot_ca <- create_correlation_plot_gg(cor_ca, "P. caryophyllaceus")
cor_plot_cru <- create_correlation_plot_gg(cor_cru, "P. cruentus")

print(cor_plot_ca)
print(cor_plot_cru)

# Save correlation plots for publication
ggsave("correlation_caryophyllaceus.png", cor_plot_ca, width = 8, height = 6, dpi = 300)
ggsave("correlation_cruentus.png", cor_plot_cru, width = 8, height = 6, dpi = 300)

#==============================================================================
# OCCUPANCY MODEL IMPLEMENTATION AND SELECTION
#==============================================================================

# Prepare unmarked data for both focal species
caryophyllaceus_data <- prepare_species_data("caryophyllaceus")
cruentus_data <- prepare_species_data("cruentus")

c <- caryophyllaceus_data$umf
cruentus_umf <- cruentus_data$umf

# Store original values for ecological interpretation of predictions
c_original <- caryophyllaceus_data$original_values
cruentus_original <- cruentus_data$original_values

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

# Execute model selection for both focal species
cat("=== RUNNING MODEL SELECTION FOR P. caryophyllaceus ===\n")
selection_ca <- model_selection_unmarked(c)

# Extract best model using AIC criterion
if (nrow(selection_ca$results) > 0) {
  best_formula_ca <- selection_ca$results$formula[1]
  best_ca <- selection_ca$models[[best_formula_ca]]
  cat("Best model for P. caryophyllaceus:", best_formula_ca, "\n")
} else {
  stop("No successful models for P. caryophyllaceus")
}

# Cruentus model selection
cat("\n=== RUNNING MODEL SELECTION FOR P. cruentus ===\n")
selection_cru <- model_selection_unmarked(cruentus_umf)

if (nrow(selection_cru$results) > 0) {
  best_formula_cru <- selection_cru$results$formula[1]
  best_cru <- selection_cru$models[[best_formula_cru]]
  cat("Best model for P. cruentus:", best_formula_cru, "\n")
} else {
  stop("No successful models for P. cruentus")
}

#==============================================================================
# ECOLOGICAL PREDICTION AND VISUALIZATION
#==============================================================================

#-------------------------------------------------------------------------------
# FUNCTION: CREATE PREDICTION PLOTS WITH ECOLOGICAL SCALES
#
# Generates partial dependence plots showing how detection and occupancy
# probabilities vary with environmental covariates. Back-transforms scaled
# covariates to original ecological units for meaningful interpretation.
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
  
  # Convert scaled ranges back to original ecological scales
  temp_range_scaled <- seq(min(umf@obsCovs$temp, na.rm = TRUE), 
                           max(umf@obsCovs$temp, na.rm = TRUE), 
                           length.out = 100)
  temp_range_original <- temp_range_scaled * original_values$temp["sd"] + original_values$temp["mean"]
  
  hum_range_scaled <- seq(min(umf@obsCovs$hum, na.rm = TRUE), 
                          max(umf@obsCovs$hum, na.rm = TRUE), 
                          length.out = 100)
  hum_range_original <- hum_range_scaled * original_values$hum["sd"] + original_values$hum["mean"]
  
  moon_range_scaled <- seq(min(umf@obsCovs$moon, na.rm = TRUE), 
                           max(umf@obsCovs$moon, na.rm = TRUE), 
                           length.out = 100)
  moon_range_original <- moon_range_scaled * original_values$moon["sd"] + original_values$moon["mean"]
  
  # For DAP (tree diameter at breast height)
  dap_range_scaled <- seq(min(umf@siteCovs$dap, na.rm = TRUE), 
                          max(umf@siteCovs$dap, na.rm = TRUE), 
                          length.out = 100)
  dap_range_original <- dap_range_scaled * original_values$dap["sd"] + original_values$dap["mean"]
  
  plots_list <- list()
  
  # TEMPERATURE EFFECT ON DETECTION PROBABILITY
  if(grepl("temp", best_formula)) {
    new_data_temp <- data.frame(
      temp = temp_range_scaled,
      hum = ifelse(grepl("hum", best_formula), mean(umf@obsCovs$hum, na.rm = TRUE), 0),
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
        y = "Detection Probability"
      ) +
      theme_minimal() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["temperature"]] <- p_temp
  }
  
  # HUMIDITY EFFECT ON DETECTION PROBABILITY
  if(grepl("hum", best_formula)) {
    new_data_hum <- data.frame(
      temp = ifelse(grepl("temp", best_formula), mean(umf@obsCovs$temp, na.rm = TRUE), 0),
      hum = hum_range_scaled,
      moon = ifelse(grepl("moon", best_formula), mean(umf@obsCovs$moon, na.rm = TRUE), 0)
    )
    
    pred_hum <- predict(best_model, type = 'det', newdata = new_data_hum, appendData = TRUE)
    pred_hum$hum_original <- hum_range_original
    
    p_hum <- ggplot(pred_hum, aes(hum_original, Predicted)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#1B9E77", alpha = 0.3) +
      geom_line(color = "#1B9E77", linewidth = 1.5) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(
        x = "Relative Humidity (%)",
        y = "Detection Probability"
      ) +
      theme_minimal() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["humidity"]] <- p_hum
  }
  
  # LUNAR CYCLE EFFECT ON DETECTION PROBABILITY
  if(grepl("moon", best_formula)) {
    new_data_moon <- data.frame(
      temp = ifelse(grepl("temp", best_formula), mean(umf@obsCovs$temp, na.rm = TRUE), 0),
      hum = ifelse(grepl("hum", best_formula), mean(umf@obsCovs$hum, na.rm = TRUE), 0),
      moon = moon_range_scaled
    )
    
    pred_moon <- predict(best_model, type = 'det', newdata = new_data_moon, appendData = TRUE)
    pred_moon$moon_original <- moon_range_original
    
    # Create ecologically meaningful moon phase labels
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
      labs(y = "Detection Probability") +
      theme_minimal() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 12, color = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["moon"]] <- p_moon
  }
  
  # TREE DIAMETER (DAP) EFFECT ON OCCUPANCY PROBABILITY
  if(grepl("dap", best_formula)) {
    new_data_dap <- data.frame(
      dap = dap_range_scaled,
      tree_rich = ifelse(grepl("tree_rich", best_formula), mean(umf@siteCovs$tree_rich, na.rm = TRUE), 0),
      tree_abu = ifelse(grepl("tree_abu", best_formula), mean(umf@siteCovs$tree_abu, na.rm = TRUE), 0)
    )
    
    pred_dap <- predict(best_model, type = 'state', newdata = new_data_dap, appendData = TRUE)
    pred_dap$dap_original <- dap_range_original
    
    p_dap <- ggplot(pred_dap, aes(dap_original, Predicted)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#33a02c", alpha = 0.3) +
      geom_line(color = "#33a02c", linewidth = 1.5) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(
        x = "Tree Diameter at Breast Height (DBH, cm)",
        y = "Occupancy Probability"
      ) +
      theme_minimal() +
      theme(
        axis.title.x = element_text(size = 16, face = "bold", margin = margin(t = 10)),
        axis.title.y = element_text(size = 16, face = "bold", margin = margin(r = 10)),
        axis.text.x = element_text(size = 14, color = "black"),
        axis.text.y = element_text(size = 14, color = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    plots_list[["dap"]] <- p_dap
  }
  
  return(plots_list)
}

# Generate ecological prediction plots for both species
plots_ca <- create_prediction_plots_original_scale(best_ca, best_formula_ca, c, c_original, "Pristimantis caryophyllaceus")
plots_cru <- create_prediction_plots_original_scale(best_cru, best_formula_cru, cruentus_umf, cruentus_original, "Pristimantis cruentus")

#-------------------------------------------------------------------------------
# FUNCTION: CREATE INTERSPECIFIC COMPARISON FIGURES
#
# Generates side-by-side comparison plots to visualize differences in ecological
# responses between the two Pristimantis species. Facilitates comparative
# ecological inference.
#
# Parameters:
#   plots_ca: Prediction plots for P. caryophyllaceus
#   plots_cru: Prediction plots for P. cruentus
#   covariate_name: Specific covariate to compare
#   title: Plot title
#-------------------------------------------------------------------------------

create_comparison_figure <- function(plots_ca, plots_cru, covariate_name, title) {
  if(covariate_name %in% names(plots_ca) && covariate_name %in% names(plots_cru)) {
    
    p_ca <- plots_ca[[covariate_name]] + 
      labs(subtitle = expression(italic("Pristimantis caryophyllaceus"))) +
      theme(plot.subtitle = element_text(face = "italic", hjust = 0.5, size = 14))
    
    p_cru <- plots_cru[[covariate_name]] + 
      labs(subtitle = expression(italic("Pristimantis cruentus"))) +
      theme(plot.subtitle = element_text(face = "italic", hjust = 0.5, size = 14))
    
    combined <- p_ca + p_cru +
      plot_layout(ncol = 2) +
      plot_annotation(
        title = title,
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
        )
      )
    
    return(combined)
  }
  return(NULL)
}

# Create and save interspecific comparison figures
if("moon" %in% names(plots_ca) && "moon" %in% names(plots_cru)) {
  moon_comparison <- create_comparison_figure(plots_ca, plots_cru, "moon", "Effect of Moon Phase on Detection Probability")
  ggsave("moon_comparison.png", moon_comparison, width = 16, height = 8, dpi = 300, bg = "white")
}

if("temperature" %in% names(plots_ca) && "temperature" %in% names(plots_cru)) {
  temp_comparison <- create_comparison_figure(plots_ca, plots_cru, "temperature", "Effect of Temperature on Detection Probability")
  ggsave("temperature_comparison.png", temp_comparison, width = 16, height = 8, dpi = 300, bg = "white")
}

if("humidity" %in% names(plots_ca) && "humidity" %in% names(plots_cru)) {
  hum_comparison <- create_comparison_figure(plots_ca, plots_cru, "humidity", "Effect of Humidity on Detection Probability")
  ggsave("humidity_comparison.png", hum_comparison, width = 16, height = 8, dpi = 300, bg = "white")
}

if("dap" %in% names(plots_ca) && "dap" %in% names(plots_cru)) {
  dap_comparison <- create_comparison_figure(plots_ca, plots_cru, "dap", "Effect of Tree Diameter on Occupancy Probability")
  ggsave("dap_comparison.png", dap_comparison, width = 16, height = 8, dpi = 300, bg = "white")
}

# Save individual species plots for publication
for(plot_name in names(plots_ca)) {
  filename <- paste0("caryophyllaceus_", plot_name, ".png")
  ggsave(filename, plots_ca[[plot_name]], width = 10, height = 8, dpi = 300, bg = "white")
}

for(plot_name in names(plots_cru)) {
  filename <- paste0("cruentus_", plot_name, ".png")
  ggsave(filename, plots_cru[[plot_name]], width = 10, height = 8, dpi = 300, bg = "white")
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

# Calculate relative importance for both species
importance_ca <- calculate_relative_importance(selection_ca)
importance_cru <- calculate_relative_importance(selection_cru)

cat("✓ Relative importance data calculated\n")

#-------------------------------------------------------------------------------
# FUNCTION: CLUSTERED RELATIVE IMPORTANCE PLOT
#
# Creates a grouped bar chart showing relative importance values for both
# species together, facilitating direct comparison of ecological drivers
# between species.
#
# Parameters:
#   importance_ca: Importance data for P. caryophyllaceus
#   importance_cru: Importance data for P. cruentus
#-------------------------------------------------------------------------------

create_clustered_relimp_plot <- function(importance_ca, importance_cru) {
  # Combine both species' data
  combined_data <- bind_rows(
    importance_ca %>% mutate(species = "Pristimantis caryophyllaceus"),
    importance_cru %>% mutate(species = "Pristimantis cruentus")
  )
  
  # Define ecological color scheme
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
  
  combined_data <- combined_data %>%
    mutate(
      label = pretty_labels[covariate],
      species = factor(species, levels = c("Pristimantis caryophyllaceus", "Pristimantis cruentus")),
      # Short names for clustering
      species_short = ifelse(species == "Pristimantis caryophyllaceus", "P. caryophyllaceus", "P. cruentus")
    )
  
  ggplot(combined_data, aes(x = importance, y = reorder(label, importance), fill = species_short)) +
    geom_col(position = position_dodge(0.8), width = 0.7, alpha = 0.8) +
    geom_text(aes(label = sprintf("%.2f", importance)), 
              position = position_dodge(0.8),
              hjust = -0.2, size = 5, color = "black") +
    scale_fill_manual(values = c("P. caryophyllaceus" = "#1f78b4", "P. cruentus" = "#33a02c")) +
    scale_x_continuous(
      limits = c(0, 1.1),
      expand = expansion(mult = c(0, 0.05)),
      breaks = seq(0, 1, 0.2)
    ) +
    labs(
      x = "Relative Importance", 
      y = NULL,
      title = "Relative Importance of Covariates in Occupancy Models",
      subtitle = "Based on model weights across all candidate models",
      fill = "Species"
    ) +
    theme_minimal() +
    theme(
      legend.position = "top",
      legend.title = element_text(face = "bold", size = 14),
      legend.text = element_text(face = "italic", size = 12),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20, margin = margin(b = 15)),
      plot.subtitle = element_text(hjust = 0.5, size = 16, color = "grey40", margin = margin(b = 20)),
      axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 15)),
      axis.text.y = element_text(face = "bold", size = 16, color = "black"),
      axis.text.x = element_text(size = 14),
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

# Create and save clustered relative importance plot
clustered_relimp <- create_clustered_relimp_plot(importance_ca, importance_cru)
ggsave("relative_importance_clustered.png", clustered_relimp, 
       width = 18, height = 10, dpi = 300, bg = "white")

cat("✓ Clustered relative importance plot saved\n")

#-------------------------------------------------------------------------------
# FUNCTION: COMBINED RELATIVE IMPORTANCE PLOT
#
# Creates side-by-side facet plot showing relative importance for both species
# separately but in a single figure for comparative assessment.
#
# Parameters:
#   importance_ca: Importance data for P. caryophyllaceus
#   importance_cru: Importance data for P. cruentus
#-------------------------------------------------------------------------------

create_combined_relimp_plot <- function(importance_ca, importance_cru) {
  # Combine both species' data
  combined_data <- bind_rows(
    importance_ca %>% mutate(species = "Pristimantis caryophyllaceus"),
    importance_cru %>% mutate(species = "Pristimantis cruentus")
  )
  
  # Define ecological color scheme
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
  
  combined_data <- combined_data %>%
    mutate(
      label = pretty_labels[covariate],
      species = factor(species, levels = c("Pristimantis caryophyllaceus", "Pristimantis cruentus"))
    )
  
  ggplot(combined_data, aes(x = importance, y = reorder(label, importance))) +
    geom_col(aes(fill = covariate), width = 0.7, alpha = 0.8, position = "dodge") +
    geom_text(aes(label = sprintf("%.2f", importance)), 
              position = position_dodge(width = 0.7),
              hjust = -0.2, size = 5, color = "black") +
    scale_fill_manual(values = colors) +
    scale_x_continuous(
      limits = c(0, 1.1),
      expand = expansion(mult = c(0, 0.05)),
      breaks = seq(0, 1, 0.2)
    ) +
    facet_wrap(~ species, ncol = 2) +
    labs(
      x = "Relative Importance", 
      y = NULL,
      title = "Relative Importance of Covariates in Occupancy Models",
      subtitle = "Based on model weights across all candidate models"
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20, margin = margin(b = 15)),
      plot.subtitle = element_text(hjust = 0.5, size = 16, color = "grey40", margin = margin(b = 20)),
      axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 15)),
      axis.text.y = element_text(face = "bold", size = 16, color = "black"),
      axis.text.x = element_text(size = 14),
      strip.text = element_text(face = "italic", size = 16, color = "black"),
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

# Create and save combined relative importance plot
combined_relimp_single <- create_combined_relimp_plot(importance_ca, importance_cru)
ggsave("relative_importance_both_species.png", combined_relimp_single, 
       width = 18, height = 10, dpi = 300, bg = "white")

cat("✓ Combined relative importance plot saved with proper font sizes\n")

#-------------------------------------------------------------------------------
# FUNCTION: INDIVIDUAL SPECIES RELATIVE IMPORTANCE PLOTS
#
# Creates separate relative importance plots for each species with consistent
# color scheme for individual species assessment.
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

# Create individual species relative importance plots
relimp_ca <- create_single_relimp_plot(importance_ca, "Pristimantis caryophyllaceus")
relimp_cru <- create_single_relimp_plot(importance_cru, "Pristimantis cruentus")

# Save individual plots
ggsave("relative_importance_caryophyllaceus.png", relimp_ca, 
       width = 10, height = 8, dpi = 300, bg = "white")
ggsave("relative_importance_cruentus.png", relimp_cru, 
       width = 10, height = 8, dpi = 300, bg = "white")

cat("✓ Individual relative importance plots saved\n")

#==============================================================================
# RESULTS DISPLAY AND SUMMARY
#==============================================================================

# Display all generated plots in R graphics device
cat("\n=== QUICK DISPLAY OF ALL ECOLOGICAL PLOTS ===\n")

# Display individual species prediction plots
cat("\n--- Pristimantis caryophyllaceus ---\n")
for(plot_name in names(plots_ca)) {
  cat("Displaying:", plot_name, "\n")
  print(plots_ca[[plot_name]])
}

cat("\n--- Pristimantis cruentus ---\n")
for(plot_name in names(plots_cru)) {
  cat("Displaying:", plot_name, "\n")
  print(plots_cru[[plot_name]])
}

# Display comparison plots
cat("\n--- Interspecific Comparison Plots ---\n")
comparison_plots <- ls(pattern = "_comparison$")
for(plot_name in comparison_plots) {
  cat("Displaying:", plot_name, "\n")
  print(get(plot_name))
}

# Display relative importance plots
cat("\n--- Relative Importance Analysis ---\n")
if(exists("relimp_ca")) {
  cat("Displaying: P. caryophyllaceus Relative Importance\n")
  print(relimp_ca)
}
if(exists("relimp_cru")) {
  cat("Displaying: P. cruentus Relative Importance\n")
  print(relimp_cru)
}
if(exists("combined_relimp_single")) {
  cat("Displaying: Combined Relative Importance (Side by Side)\n")
  print(combined_relimp_single)
}
if(exists("clustered_relimp")) {
  cat("Displaying: Clustered Relative Importance (Both Species Together)\n")
  print(clustered_relimp)
}

#-------------------------------------------------------------------------------
# ECOLOGICAL ANALYSIS SUMMARY
#
# Provides concise summary of key findings for both focal species, including
# best models, AIC values, and ecological interpretation of results.
#-------------------------------------------------------------------------------

cat("\n=== ECOLOGICAL ANALYSIS SUMMARY ===\n")
cat("Pristimantis caryophyllaceus:\n")
cat("  Best model:", best_formula_ca, "\n")
cat("  AIC:", round(best_ca@AIC, 2), "\n")
cat("  Ecological drivers identified:", names(plots_ca), "\n\n")

cat("Pristimantis cruentus:\n")
cat("  Best model:", best_formula_cru, "\n")
cat("  AIC:", round(best_cru@AIC, 2), "\n")
cat("  Ecological drivers identified:", names(plots_cru), "\n\n")

cat("Comparative figures generated:\n")
if(!is.null(moon_comparison)) cat("- Lunar cycle effects on detection\n")
if(!is.null(temp_comparison)) cat("- Temperature effects on detection\n")
if(!is.null(hum_comparison)) cat("- Humidity effects on detection\n")

cat("\nRelative importance analyses completed:\n")
cat("- Clustered bar chart (both species)\n")
cat("- Combined facet plot\n")
cat("- Individual species plots\n")

cat("\n✅ OCCUPANCY MODELING ANALYSIS COMPLETE\n")
cat("All ecological plots and analyses saved for publication.\n")