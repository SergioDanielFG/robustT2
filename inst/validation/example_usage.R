#' ============================================================================
#' COMPLETE EXAMPLE: Comparing All Three Methodologies
#' ============================================================================
#'
#' This example demonstrates how to:
#' 1. Simulate data with controlled contamination
#' 2. Apply all three methodologies
#' 3. Compare results visually and numerically
#'
#' Author: Sergio Daniel Frutos Galarza
#' ============================================================================

library(robustT2)
library(dplyr)
library(ggplot2)

# ============================================================================
# STEP 1: SIMULATE DATA
# ============================================================================

cat("\n=== STEP 1: Simulating Data ===\n")

# Scenario with 10% outliers in Phase 1
set.seed(12345)
sim_data <- simulate_pharma_batches(
  obs_per_batch = 30,
  seed = 12345,
  outlier_fraction_phase1 = 0.10,  # 10% outliers
  shift_factor = 1.0                # Standard shift
)

cat("Total observations:", nrow(sim_data), "\n")
cat("Total batches:", length(unique(sim_data$Batch)), "\n")
cat("Outliers in Phase 1:", sum(sim_data$Outlier & sim_data$Phase == "Phase 1"), "\n\n")

# Separate phases
phase1_data <- subset(sim_data, Phase == "Phase 1")
phase2_data <- subset(sim_data, Phase == "Phase 2")

variables <- c("Concentration", "Humidity", "Dissolution", "Density")

# ============================================================================
# STEP 2: METHOD 1 - MCD + STATIS (Robust)
# ============================================================================

cat("=== STEP 2: Applying MCD + STATIS (Robust) ===\n")

robust_p1 <- robust_statis_phase1(
  data = phase1_data,
  variables = variables
)

robust_p2 <- robust_statis_phase2(
  new_data = phase2_data,
  variables = variables,
  medians = robust_p1$global_medians,
  mads = robust_p1$global_mads,
  compromise_matrix = robust_p1$compromise_matrix,
  global_center = robust_p1$global_center
)

cat("Phase 1 batches analyzed:", nrow(robust_p1$batch_statistics), "\n")
cat("Phase 2 batches analyzed:", nrow(robust_p2$t2_stats_by_batch), "\n")
cat("Control limit (threshold):", round(robust_p2$threshold, 2), "\n\n")

# ============================================================================
# STEP 3: METHOD 2 - Classical Mean/Cov + STATIS
# ============================================================================

cat("=== STEP 3: Applying Classical + STATIS ===\n")

classical_statis_p1 <- classical_statis_phase1(
  data = phase1_data,
  variables = variables
)

classical_statis_p2 <- classical_statis_phase2(
  new_data = phase2_data,
  variables = variables,
  compromise_matrix = classical_statis_p1$compromise_matrix,
  global_center = classical_statis_p1$global_center,
  global_means = classical_statis_p1$global_means,
  global_sds = classical_statis_p1$global_sds
)

cat("Phase 1 batches analyzed:", nrow(classical_statis_p1$batch_statistics), "\n")
cat("Phase 2 batches analyzed:", nrow(classical_statis_p2$batch_statistics), "\n")
cat("Control limit (threshold):", round(classical_statis_p2$threshold, 2), "\n\n")

# ============================================================================
# STEP 4: METHOD 3 - Classical Hotelling T²
# ============================================================================

cat("=== STEP 4: Applying Classical Hotelling T² ===\n")

hotelling_p1 <- hotelling_t2_phase1(
  data = phase1_data,
  variables = variables
)

hotelling_p2 <- hotelling_t2_phase2(
  new_data = phase2_data,
  variables = variables,
  center = hotelling_p1$center,
  covariance = hotelling_p1$covariance
)

cat("Phase 1 batches analyzed:", nrow(hotelling_p1$batch_statistics), "\n")
cat("Phase 2 batches analyzed:", nrow(hotelling_p2$batch_statistics), "\n")
cat("Control limit (threshold):", round(hotelling_p1$threshold, 2), "\n\n")

# ============================================================================
# STEP 5: COMPARE RESULTS
# ============================================================================

cat("=== STEP 5: Comparing Results ===\n\n")

# Combine Phase 2 results
results_combined <- data.frame(
  Batch = robust_p2$t2_stats_by_batch$Batch,
  Robust_T2 = robust_p2$t2_stats_by_batch$T2_Stat,
  Classical_STATIS_T2 = classical_statis_p2$batch_statistics$T2_Stat,
  Hotelling_T2 = hotelling_p2$batch_statistics$T2_Stat
)

# Add true status
batch_status <- phase2_data %>%
  select(Batch, Status) %>%
  distinct()

results_combined <- results_combined %>%
  left_join(batch_status, by = "Batch")

# Add detection flags
threshold <- qchisq(0.9973, df = length(variables))
results_combined <- results_combined %>%
  mutate(
    Robust_Detected = Robust_T2 > threshold,
    Classical_STATIS_Detected = Classical_STATIS_T2 > threshold,
    Hotelling_Detected = Hotelling_T2 > threshold
  )

# Print comparison table
cat("Phase 2 Batch Detection Results:\n")
cat("================================\n\n")
print(results_combined[, c("Batch", "Status", "Robust_Detected",
                           "Classical_STATIS_Detected", "Hotelling_Detected")])

# Calculate detection rates
cat("\n\nDetection Summary:\n")
cat("==================\n\n")

out_of_control_batches <- results_combined %>%
  filter(Status == "Out of Control")

under_control_batches <- results_combined %>%
  filter(Status == "Under Control")

cat("Out-of-Control Batches (Should detect):\n")
cat("  Robust (MCD + STATIS):",
    sum(out_of_control_batches$Robust_Detected), "/", nrow(out_of_control_batches), "\n")
cat("  Classical + STATIS   :",
    sum(out_of_control_batches$Classical_STATIS_Detected), "/", nrow(out_of_control_batches), "\n")
cat("  Hotelling T²         :",
    sum(out_of_control_batches$Hotelling_Detected), "/", nrow(out_of_control_batches), "\n\n")

cat("Under-Control Batches (Should NOT detect):\n")
cat("  Robust (MCD + STATIS):",
    sum(!under_control_batches$Robust_Detected), "/", nrow(under_control_batches), "\n")
cat("  Classical + STATIS   :",
    sum(!under_control_batches$Classical_STATIS_Detected), "/", nrow(under_control_batches), "\n")
cat("  Hotelling T²         :",
    sum(!under_control_batches$Hotelling_Detected), "/", nrow(under_control_batches), "\n\n")

# ============================================================================
# STEP 6: VISUALIZATION
# ============================================================================

cat("=== STEP 6: Creating Visualization ===\n")

# Reshape data for plotting (without tidyr dependency)
plot_data <- rbind(
  data.frame(
    Batch = results_combined$Batch,
    Method = "MCD + STATIS",
    T2_Statistic = results_combined$Robust_T2,
    Status = results_combined$Status
  ),
  data.frame(
    Batch = results_combined$Batch,
    Method = "Classical + STATIS",
    T2_Statistic = results_combined$Classical_STATIS_T2,
    Status = results_combined$Status
  ),
  data.frame(
    Batch = results_combined$Batch,
    Method = "Hotelling T²",
    T2_Statistic = results_combined$Hotelling_T2,
    Status = results_combined$Status
  )
)

plot_data$Method <- factor(plot_data$Method,
                           levels = c("MCD + STATIS", "Classical + STATIS", "Hotelling T²"))

# Create comparison plot
p <- ggplot(plot_data, aes(x = Batch, y = T2_Statistic, color = Method, shape = Method)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_hline(yintercept = threshold, linetype = "dashed", color = "red", size = 0.8) +
  geom_rect(data = results_combined,
            aes(xmin = as.numeric(factor(Batch)) - 0.4,
                xmax = as.numeric(factor(Batch)) + 0.4,
                ymin = -Inf, ymax = Inf,
                fill = Status),
            alpha = 0.2, inherit.aes = FALSE) +
  scale_color_manual(values = c("MCD + STATIS" = "#1f77b4",
                                 "Classical + STATIS" = "#ff7f0e",
                                 "Hotelling T²" = "#2ca02c")) +
  scale_fill_manual(values = c("Under Control" = "lightgreen",
                                "Out of Control" = "lightsalmon")) +
  labs(
    title = "Phase 2: Comparison of Control Chart Methods",
    subtitle = "Dashed line = Control limit (χ² 99.73%)",
    x = "Batch",
    y = "T² Statistic",
    color = "Method",
    shape = "Method",
    fill = "True Status"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p)

cat("\n✓ Example completed successfully!\n\n")
cat("Key Observations:\n")
cat("- MCD + STATIS is robust to outliers in Phase 1\n")
cat("- Classical methods may show inflated statistics due to contamination\n")
cat("- All methods should detect out-of-control batches in Phase 2\n")
cat("\nFor comprehensive benchmarking, run: source('inst/validation/quick_test.R')\n\n")
