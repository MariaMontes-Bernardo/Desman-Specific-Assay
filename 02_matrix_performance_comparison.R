#' #########################################################################
#' Project: Non-invasive detection of Iberian desman (Galemys pyrenaicus) using environmental DNA.
#' Script_02: Matrix Performance Comparison
#' Purpose: Evaluate qPCR performance across different environmental matrices
#' #########################################################################

# --------------------------------------------------------------------------
# SECTION 1:  SETUP & LIBRARIES ----
# --------------------------------------------------------------------------

library(readxl)       # to read Excel files
library(dplyr)        # for data manipulation
library(ggplot2)      # for plotting
library(patchwork)    # to combine multiple plots
library(multcompView) # to generate significance letters
library(car)
library(patchwork)

# --------------------------------------------------------------------------
# SECTION 2: DATA LOADING ----
# --------------------------------------------------------------------------

# Import data form Excel
matrix_raw <- read_excel("data/matrix_data.xlsx")

# --------------------------------------------------------------------------
# SECTION 3: DATA CLEANING & TRANSFORMATION ----
# --------------------------------------------------------------------------

matrix_data <- matrix_raw %>%
  # Remove rows with missing Ct values
  filter(!is.na(Ct)) %>%
  mutate(
    #Ensure "Ct" is treatened as a numeric and 'Matrix' is treatened as a categorical factor
    Ct = as.numeric(Ct),
    Matrix = as.factor(Matrix),
  )

head (matrix_data)

# --------------------------------------------------------------------------
# SECTION 4: STATUSTUCAL ANALYSIS ----
# --------------------------------------------------------------------------

#4.1 Descriptive Statistics by Matrix ----
# Calculate mean, standard deviation, and sample size for each group

matrix_summary <- matrix_data %>%
  group_by(Matrix) %>%
  summarise(
    mean_ct = mean(Ct, na.rm = TRUE),
    sd_ct = sd(Ct, na.rm = TRUE),
    n = n(),
    se_ct = sd_ct / sqrt(n),
    porcentual_detection = mean (!is.na(Ct) & Ct < 35)*100
  )
    
print(matrix_summary)

# 4.2 Analysis of Variance (ANOVA) ----

#Testing if the Matrix type significantly affects Ct values
matrix_model <- lm(Ct ~ Matrix, data = matrix_data)
anova_res    <- anova(matrix_model)

print(anova_res)

#Testing Normality and homoscedasticity
Normality_anova <- shapiro.test(residuals(matrix_model))
print(Normality_anova)

Homoscedasticity_anova <- car::leveneTest(Ct~Matrix, data = matrix_data)
print(Homoscedasticity_anova)

# 4.3. Post-hoc Testing (Tukey HSD) ----
# Identify which specific matrices differ from each other

tukey_res <- TukeyHSD(aov(matrix_model))
print(tukey_res)

# --------------------------------------------------------------------------
# SECTION 5: VISUALIZATION ----
# --------------------------------------------------------------------------

# 5.1. Create a boxplot Ct values. This figure displays the distribution of Ct values for each sample matrice. 
p1_matrix <- ggplot(matrix_data, aes(x = Matrix, y = Ct, fill = Matrix)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.8, lwd = 0.5, color = "black", width = 0.6) +
  
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.2, color = "black") + 
  
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5, color ="black") +
  
  scale_fill_manual(values = c(
    "Faeces" = "#56B4E9",   
    "Hair"   = "#009E73",   
    "Tissue" = "#E69F00"  
  )) +
  
  labs( x = "Sample Matrix", y = "Ct value") +
  
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )


print(p1_matrix)

# 5.2. Barplot showing the percentage of successful detections (Ct < 35) per matrice. 
p2_matrix <- ggplot(matrix_summary, aes(x = Matrix, y = porcentual_detection, fill = Matrix)) +
  
  geom_col(color = "black", lwd = 0.5, alpha = 0.8, width = 0.7) +
  
  scale_fill_manual(values = c(
    "Faeces" = "#56B4E9",   
    "Hair"   = "#009E73",   
    "Tissue" = "#E69F00"    
  )) +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, 100)) + 
  
  labs(x = "Sample Matrix", y = "Detection rate (%)") +
  
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )
print(p2_matrix)

# 5.3. Summary plot showing mean Ct with standard deviations for each matrix. 

p3_matrix <- ggplot(matrix_summary, aes(x = Matrix, y = mean_ct, fill = Matrix)) +
  
  geom_col(color = "black") +
  
  geom_errorbar(
    aes(ymin = mean_ct - sd_ct, ymax = mean_ct + sd_ct),
    width = 0.2,
    color = "black"
  ) +
  
  scale_fill_manual(values = c(
    "Faeces" = "#56B4E9",   
    "Hair"   = "#009E73",   
    "Tissue" = "#E69F00"    
  )) +
  
  scale_y_continuous(expand = expansion (mult = c(0, 0.05))) +
  
  labs(x = "Sample Matrix", y = "Mean Ct value") +
  
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text (face = "bold"),
    legend.position = "none"
  )

print(p3_matrix)

# 5. 4. Combined figue panel. All three figures are arranged together.

combined_plot <- (p1_matrix / (p2_matrix | p3_matrix)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 14))

combined_plot + plot_layout(heights = c(1.5, 1))

print(combined_plot)

# --------------------------------------------------------------------------
# SECTION 6: EXPORTING RESULTS ----
# --------------------------------------------------------------------------

# 6.1. Save the plots in high resolution
ggsave("figures/figure_2_matrix_comparison_plot1.tiff", 
       plot = p1_matrix, width = 7, height = 5, dpi = 300, compression = "lzw")

ggsave("figures/figure_3_matrix_comparison_plot2.tiff", 
       plot = p2_matrix, width = 7, height = 5, dpi = 300, compression = "lzw")

ggsave("figures/figure_3_matrix_comparison_plot3.tiff",
       plot = p3_matrix, width = 7, height = 5, dpi = 300, compression = "lzw")

ggsave("figures/figure_4_matrix_comparison_combined.tiff", 
       plot = combined_plot, width = 7, height = 5, dpi = 300, compression = "lzw")

# 6.2 Save statistical summaries to a text file
sink("output/matrix_stats_results.txt")
cat("--- SUMMARY STATISTICS ---\n")
print(matrix_summary)
cat("\n--- ANOVA RESULTS ---\n")
print(anova_res)
cat("\n--- SHAPIRO-WILD TEST ---\n")
print(Normality_anova)
cat("\n--- SHAPIRO-WILD TEST ---\n")
print(Homoscedasticity_anova)
cat("\n--- TUKEY POST-HOC TEST ---\n")
print(tukey_res)
sink()
