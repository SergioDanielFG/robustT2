#' ============================================================================
#' QUICK VALIDATION TEST
#' ============================================================================
#'
#' This script runs a quick validation of the three methodologies with
#' reduced replications (5 instead of 30) for rapid testing.
#'
#' Use this to verify everything is working before running the full benchmark.
#' ============================================================================

# Load required packages
suppressPackageStartupMessages({
  library(robustT2)
  library(dplyr)
  library(ggplot2)
})

# Source the benchmark functions
benchmark_script <- "inst/validation/benchmark_methods.R"
if (!file.exists(benchmark_script)) {
  stop("Cannot find benchmark_methods.R. Make sure you're in the package root directory.")
}
source(benchmark_script)

cat("\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║  QUICK VALIDATION TEST (5 replications)                           ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

# Select a subset of scenarios for quick testing
quick_scenarios <- list(
  scenarios[[1]],  # Clean
  scenarios[[3]],  # Moderate contamination
  scenarios[[4]]   # High contamination
)

cat("Testing", length(quick_scenarios), "scenarios with 5 replications each...\n\n")

# Run quick benchmark
start_time <- Sys.time()
quick_results <- run_benchmark(quick_scenarios, n_replications = 5)
end_time <- Sys.time()

# Aggregate results
summary_df <- aggregate_results(quick_results)

# Print results
cat("\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║  QUICK TEST RESULTS                                                ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

# Format method names for display
summary_df$Method <- factor(summary_df$Method,
                            levels = c("robust", "classical_statis", "hotelling"),
                            labels = c("MCD + STATIS", "Classical + STATIS", "Hotelling T²"))

print(summary_df, row.names = FALSE)

cat("\n")
cat("Time elapsed:", round(difftime(end_time, start_time, units = "mins"), 2), "minutes\n")

# Generate plots
cat("\nGenerating comparison plots...\n")
p1 <- plot_comparison(summary_df, "TPR")
p2 <- plot_comparison(summary_df, "FPR")
p3 <- plot_comparison(summary_df, "Accuracy")

# Display plots
print(p1)
print(p2)
print(p3)

# Summary statistics
cat("\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║  SUMMARY BY METHOD                                                 ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

method_summary <- summary_df %>%
  group_by(Method) %>%
  summarise(
    Avg_TPR = mean(TPR_mean, na.rm = TRUE),
    Avg_FPR = mean(FPR_mean, na.rm = TRUE),
    Avg_Accuracy = mean(Accuracy_mean, na.rm = TRUE),
    .groups = "drop"
  )

print(method_summary, row.names = FALSE)

# Interpretation
cat("\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║  INTERPRETATION                                                    ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

best_tpr <- method_summary$Method[which.max(method_summary$Avg_TPR)]
best_fpr <- method_summary$Method[which.min(method_summary$Avg_FPR)]
best_acc <- method_summary$Method[which.max(method_summary$Avg_Accuracy)]

cat("Best Sensitivity (TPR):", as.character(best_tpr), "\n")
cat("Best Specificity (lowest FPR):", as.character(best_fpr), "\n")
cat("Best Accuracy:", as.character(best_acc), "\n")

cat("\n")
cat("✓ Quick test completed successfully!\n")
cat("\n")
cat("To run the full benchmark (30 replications), use:\n")
cat("  source('inst/validation/benchmark_methods.R')\n")
cat("  results <- main_benchmark(n_replications = 30, save_results = TRUE)\n")
cat("\n")
