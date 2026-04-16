#' #########################################################################
#' Project: Non-invasive detection of Iberian desman (Galemys pyrenaicus) using environmental DNA.
#' Script_01: qPCR Standard Curve and Detection Limits
#' Purpose: Calculate qPCR efficiency for the new assay
#' #########################################################################

# --------------------------------------------------------------------------
# SECTION 1:  Load Libraries
# --------------------------------------------------------------------------

library (tidyverse)
library (broom)
library (MASS)
library(readxl)
library(dplyr)

# --------------------------------------------------------------------------
# SECTION 2: Load Data
# --------------------------------------------------------------------------

sc_data <- read_excel("data/standard_curve_data.xlsx")

# --------------------------------------------------------------------------
# SECTION 3: Define qPCR Parameters and Initial Concentration
# --------------------------------------------------------------------------

# 1. Constants for molecular weight conversion ----
Avogadro <- 6.022e23
bp_weight <- 650        # Average molecular weight of a double-stranded bp (g/mol)
vol_reaction <- 5       # Volume of DNA template per reaction (µL)
fragment_length <- 166  # Target fragment length (bp)

# 2. Initial stock concentration (ng/µL) used as the starting point for dilutions ----
initial_stock_conc <- 2 

# --------------------------------------------------------------------------
# SECTION 4: Data Procesing and Copy Number Calculation
# --------------------------------------------------------------------------

# 1. We use the inicial concentration and dilution factors to determine copy number:----
sc_data <- sc_data %>%
  mutate(
    # Safely convert dilution strings (e.g., "1/10" to numemric values)
    dilution_factor = sapply(Dilution_range, function(x) eval(parse(text = x))),
    
    # Calculate real concentration in the current dilution (ng/µL)
    Concentration_real = initial_stock_conc * dilution_factor,
    
    # Calculate copies per reaction
    copies_per_reaction = (Concentration_real * vol_reaction * Avogadro) /
      (fragment_length * 1e9 * bp_weight),
    
    # Calculate log10 (copies per reacton)
    log10_copies = log10(copies_per_reaction)
  )


# --------------------------------------------------------------------------
# SECTION 5: Verify Calculated Values
# --------------------------------------------------------------------------

head(sc_data[, c("Sample","Dilution_range","Concentration_real","copies_per_reaction","CT")])

# --------------------------------------------------------------------------
# SECTION 6: Linear Regression and Efficiency Metrics
# --------------------------------------------------------------------------

# 1. We use log10_copies (calculated in section 4) for the linear model ----
fit_sc_data <- lm(CT ~ log10(copies_per_reaction), data = sc_data)
summary(fit_sc_data)

# 2. Extract Parameters ----
intercept <- coef(fit_sc_data)[1]
slope <- coef(fit_sc_data)[2]
r2 <- summary(fit_sc_data)$r.squared
efficiency <- (10^(-1/slope) - 1) * 100

# 3. Print results to console ----
cat("--- qPCR Performance Metrics ---\n")
cat("Intercept:", round(intercept, 4), "\n")
cat("Slope:",     round(slope, 4),     "\n")
cat("R²:",        round(r2, 4),        "\n")
cat("Efficiency (%):", round(efficiency, 2), "%\n")
cat("--------------------------------\n")

# --------------------------------------------------------------------------
# SECTION 7: Visualization (Standard Curve Plot)
# --------------------------------------------------------------------------

# 1. Create mathematical labels for the plot ----
eq_label <- bquote(y == .(round(slope, 2)) * x + .(round(intercept, 2)))
r2_label <- bquote(R^2 == .(round(r2, 3)))
eff_label <- bquote(E == .(round(efficiency, 1)) * "%")

# 2. Determine dynamic position of labels ----
# We use log10_copies directly from sc_data
x_log <- sc_data$log10_copies

if (slope < 0) {
  # Negative slope: text at the top right
  x_pos <- max(x_log) - 0.2
  y_pos <- max(sc_data$CT) - 0.5
  h_just <- 1
} else {
  # Positive slope: text at the top left
  x_pos <- min(x_log) + 0.2
  y_pos <- max(sc_data$CT) - 0.5
  h_just <- 0
}

# 3. Generate the Plot ----
p_std <- ggplot(sc_data, aes(x = x_log, y = CT)) +
  geom_point(color = "black", size = 2) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dotted") +
  annotate("text", x = x_pos, y = y_pos, label = deparse(eq_label),
           hjust = h_just, vjust = 1, size = 4, parse = TRUE) +
  annotate("text", x = x_pos, y = y_pos - 1.2, label = deparse(r2_label),
           hjust = h_just, vjust = 1, size = 4, parse = TRUE) +
  annotate("text", x = x_pos, y = y_pos - 2.4, label = deparse(eff_label),
           hjust = h_just, vjust = 1, size = 4, parse = TRUE) +
  labs(
    title = "qPCR Standard Curve",
    x = expression(log[10]~"(Copies per Reaction)"),
    y = "Ct"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    plot.margin = margin(20, 20, 20, 20)
  )

# --------------------------------------------------------------------------
# SECTION 8: Save Plot to Folder
# --------------------------------------------------------------------------

ggsave("figures/figure_1_standard_curve.tiff", 
       plot = p_std, 
       device = "tiff", 
       width = 6, 
       height = 5, 
       units = "in",
       dpi = 300, 
       compression = "lzw")

cat("Gráfico guardado en la carpeta 'figures/'\n")