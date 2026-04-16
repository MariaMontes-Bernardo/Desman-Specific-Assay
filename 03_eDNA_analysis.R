#' #########################################################################
#' Project: Non-invasive detection of Iberian desman (Galemys pyrenaicus) using environmental DNA.
#' Script_03: eDNA Analysis
#' Purpose: Evaluate qPCR performance across different environmental matrices
#' #########################################################################

# --------------------------------------------------------------------------
# SECTION 1:  SETUP & LIBRARIES ----
# --------------------------------------------------------------------------
# Load necessary libraries for data wrangling, visualization, and modeling
library(tidyverse)  # Includes dplyr, ggplot2, etc.
library(readxl)     # Excel import
library(scales)     # Formatting plot scales
library(patchwork)  # Combining multiple plots
library(glmmTMB)    # Generalized Linear Mixed Models
library(emmeans)    # Post-hoc comparisons
library(car)        # Analysis of Deviance (Anova)

# --------------------------------------------------------------------------
# SECTION 2: DATA LOADING ----
# --------------------------------------------------------------------------

edna_data <- read_excel("data/edna_data.xlsx")

# --------------------------------------------------------------------------
# SECTION 3: DATA PROCESING ----
# --------------------------------------------------------------------------

edna_data <- edna_data %>%
  mutate(
    Copies_uL = as.numeric(Copies_uL),
    Time = factor(Time, levels = c("4-7", "12-15", "21-24", "24")),
    WaterType = as.factor(WaterType),
    # Create a unique ID for each sampling unit (to avoid pseudoreplication)
    Site_ID = as.factor(paste(WaterType, Time, sep="_"))
  )

# --------------------------------------------------------------------------
# SECTION 4: POSITIVITY CRITERIA ----
# --------------------------------------------------------------------------
# According to study standards: 
# A reaction is considered positive if at least 2 positive droplets are detected.
edna_data <- edna_data %>%
  mutate(
    Positive = ifelse(Microchambers > 2, 1, 0),
    Detected = Positive # Alias for detection analysis
  )

# --------------------------------------------------------------------------
# SECTION 5: STATISTICAL ANALYSIS: DESCRIPTIVE ----
# --------------------------------------------------------------------------

summary_edna <- edna_data %>%
  group_by(WaterType, Time) %>%
  summarise(
    N = n(),                                     
    Positives = sum(Positive),                  
    Detection_Rate = mean(Positive) * 100,       
    Mean_Copies = mean(Copies_uL, na.rm = TRUE), 
    SD = sd(Copies_uL, na.rm = TRUE),            
    Median = median(Copies_uL, na.rm = TRUE),    
    Min = min(Copies_uL, na.rm = TRUE),          
    Max = max(Copies_uL, na.rm = TRUE)           
  ) %>%
  ungroup()

print(summary_edna)


# --------------------------------------------------------------------------
# SECTION 6: STATISTICAL ANALYSIS: GLMM APPROACH ----
# --------------------------------------------------------------------------

# 6.1. Detection Model (Binomial) ----
# Modeling detection probability (Presence/Absence)
glmm_det <- glmmTMB(Detected ~ WaterType + Time + (1|Site_ID), 
                    family = binomial, data = edna_data)

# Global Significance (Wald Chi-square)
# Using Type II Anova for unbalanced desings (common in eDNA)
print("--- Analysis of Deviance: Detection Model ---")
anova_glmm_det <- Anova(glmm_det, type = "II")
print(anova_glmm_det)

# 6.2. Concentration Model (Gamma) ----
# Modeling concentration only for positive detections
glmm_quant <- glmmTMB(Copies_uL ~ WaterType + Time + (1|Site_ID), 
                      family = Gamma(link = "log"), 
                      data = subset(edna_data, Detected == 1))

print("--- Analysis of Deviance: Concentration Model ---")
anova_glmm_quant <- Anova(glmm_quant, type = "II")
print(anova_glmm_quant)

# 6.3. Post-Hoc Comparisons ----
# Extracting marginal means for the manuscript
# Detection probability by Habitat (WaterType)
eff_det <- emmeans(glmm_det, pairwise ~ WaterType, type = "response")
print(eff_det)

# Concentration by Intervale Time
eff_quant_time <- emmeans(glmm_quant, pairwise ~ Time, type = "response")
print(eff_quant_time)

# Concentration by Habitat (WaterType)
eff_quant_habitat <- emmeans(glmm_quant, pairwise ~ WaterType, type = "response")
print(eff_quant_habitat)

# --------------------------------------------------------------------------
# SECTION 7: DATA VISUALIZATION ----
# --------------------------------------------------------------------------

# 7.1. Concentration Distribution by Habitat (WaterType) ----
edna_plot1 <- ggplot(edna_data %>% filter(Positive == 1),
             aes(x = WaterType, y = Copies_uL, fill = WaterType)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.8, lwd = 0.5, color = "black") +
  
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5, color = "black") +
 
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 3.5, color = "black") +
  
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),
               geom = "errorbar", width = 0.2, color = "black") +
  
  scale_fill_manual(values = c(
    "Run"   = "#56B4E9",  
    "Riffle"   = "#009E73",  
    "Pool"= "#E69F00"   
  )) +
  
  scale_y_log10(
    breaks = c(0.1, 1, 10), 
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  labs(y = expression(bold(eDNA~concentration~(copies/mu*L))), 
       x = "Water type") +
  
  theme_bw() +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )

print(edna_plot1)

# 7.2. Concentration Distribution by Habitar and Interval Time ----
edna_plot2 <- ggplot(edna_data %>% filter(Positive == 1),
             aes(x = Time, y = Copies_uL, fill = Time)) +
  
  geom_boxplot(outlier.shape = NA, alpha = 0.8, lwd = 0.5, color = "#222222") +
  
  geom_jitter(width = 0.15, size = 1, alpha = 0.4, color = "black") +
  
  stat_summary(fun = mean, geom = "point",
               shape = 18, size = 3.5, color = "black") +
  
  stat_summary(fun.data = mean_sdl, fun.args = list(mult = 1),
               geom = "errorbar", width = 0.25, color = "black") +
  
  facet_wrap(~ WaterType) +
  
  scale_y_log10(
    breaks = c(0.1, 1, 10, 100), # Ajusta estos valores según tu rango real,
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  scale_fill_manual(values = c(
    "4-7"   = "#B3D9FF",
    "12-15" = "#66B2FF",
    "21-24" = "#0066CC",
    "24"    = "#003366"
  )) +
  
  labs(x = "Exposure time",
       y = expression(bold(eDNA~concentration~(copies/mu*L)))) +
  
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "none"
  )

print(edna_plot2)

# --------------------------------------------------------------------------
# SECTION 8: EXPORTING RESULTS ----
# --------------------------------------------------------------------------
# 8.1. Save statistical summaries to a text file
sink("output/edna_results.txt")
cat("--- SUMMARY STATISTICS ---\n")
print(summary_edna)
cat("\n--- BINOMIAL GLMM RESULTS ---\n")
print(glmm_det)
cat("\n--- Analysis of Deviance: Detection Model ---\n")
print(anova_glmm_det)
cat("\n--- GAMMA GLMM RESULTS ---\n")
print(glmm_quant)
cat("\n--- Analysis of Deviance: Concentration Model ---\n")
print(anova_glmm_quant)
cat("\n--- Post-Hoc Comparison:Detection probability by Habitat ---\n")
print(eff_det)
cat("\n--- Post-Hoc Comparison:Concentration by Intervale Time ---\n")
print(eff_quant_time)
cat("\n--- Post-Hoc Comparison:Concentration by Habitat ---\n")
print(eff_quant_habitat)
sink()

# 8.2. Save the plots in high resolution

ggsave("figures/figure_5_edna_plot1.tiff", 
       plot = edna_plot1, width = 7, height = 5, dpi = 300, compression = "lzw")

ggsave("figures/figure_6_edna_plot2.tiff", 
       plot = edna_plot2, width = 7, height = 5, dpi = 300, compression = "lzw")
