#' ============================================================================
#' COMPREHENSIVE VALIDATION AND BENCHMARKING SCRIPT
#' ============================================================================
#'
#' Compares three multivariate control chart methodologies:
#'   1. MCD + STATIS (Robust)
#'   2. Classical Mean/Cov + STATIS
#'   3. Classical Hotelling T²
#'
#' Author: Sergio Daniel Frutos Galarza
#' Date: 2025
#' ============================================================================

library(robustT2)
library(dplyr)
library(ggplot2)

# ============================================================================
# 1. SIMULATION SCENARIOS
# ============================================================================

#' Define simulation scenarios with varying contamination levels
scenarios <- list(
  list(
    name = "Scenario 1: Clean (No outliers)",
    outlier_fraction = 0.00,
    shift_factor = 1.0,
    description = "Baseline scenario - no contamination in Phase 1"
  ),
  list(
    name = "Scenario 2: Mild contamination (5% outliers)",
    outlier_fraction = 0.05,
    shift_factor = 1.0,
    description = "5% outliers in Phase 1, standard shift in Phase 2"
  ),
  list(
    name = "Scenario 3: Moderate contamination (10% outliers)",
    outlier_fraction = 0.10,
    shift_factor = 1.0,
    description = "10% outliers in Phase 1, standard shift in Phase 2"
  ),
  list(
    name = "Scenario 4: High contamination (20% outliers)",
    outlier_fraction = 0.20,
    shift_factor = 1.0,
    description = "20% outliers in Phase 1, standard shift in Phase 2"
  ),
  list(
    name = "Scenario 5: Moderate contamination + Strong shift",
    outlier_fraction = 0.10,
    shift_factor = 1.5,
    description = "10% outliers in Phase 1, strong shift in Phase 2"
  ),
  list(
    name = "Scenario 6: High contamination + Weak shift",
    outlier_fraction = 0.20,
    shift_factor = 0.5,
    description = "20% outliers in Phase 1, weak shift in Phase 2"
  )
)

# ============================================================================
# 2. PERFORMANCE METRICS FUNCTIONS
# ============================================================================

#' Calculate performance metrics for Phase 2 detection
#'
#' @param batch_stats Data frame with Batch and T2_Stat columns
#' @param phase2_data Original Phase 2 data with Status column
#' @param threshold Control limit (chi-squared quantile)
#'
#' @return List with performance metrics
calculate_metrics <- function(batch_stats, phase2_data, threshold) {

  # Merge with true status
  batch_status <- phase2_data %>%
    select(Batch, Status) %>%
    distinct()

  results <- batch_stats %>%
    left_join(batch_status, by = "Batch") %>%
    mutate(
      Detected = T2_Stat > threshold,
      TruePositive = (Status == "Out of Control") & Detected,
      FalsePositive = (Status == "Under Control") & Detected,
      TrueNegative = (Status == "Under Control") & !Detected,
      FalseNegative = (Status == "Out of Control") & !Detected
    )

  # Calculate metrics
  TP <- sum(results$TruePositive)
  FP <- sum(results$FalsePositive)
  TN <- sum(results$TrueNegative)
  FN <- sum(results$FalseNegative)

  # Sensitivity (True Positive Rate) - ability to detect out-of-control batches
  TPR <- if ((TP + FN) > 0) TP / (TP + FN) else NA

  # Specificity (True Negative Rate) - ability to not flag under-control batches
  TNR <- if ((TN + FP) > 0) TN / (TN + FP) else NA

  # False Positive Rate (Type I error)
  FPR <- if ((FP + TN) > 0) FP / (FP + TN) else NA

  # False Negative Rate (Type II error)
  FNR <- if ((FN + TP) > 0) FN / (FN + TP) else NA

  # Accuracy
  ACC <- if ((TP + TN + FP + FN) > 0) (TP + TN) / (TP + TN + FP + FN) else NA

  # F1 Score
  Precision <- if ((TP + FP) > 0) TP / (TP + FP) else NA
  F1 <- if (!is.na(Precision) && !is.na(TPR) && (Precision + TPR) > 0) {
    2 * (Precision * TPR) / (Precision + TPR)
  } else {
    NA
  }

  return(list(
    TP = TP, FP = FP, TN = TN, FN = FN,
    TPR = TPR, TNR = TNR, FPR = FPR, FNR = FNR,
    Accuracy = ACC, F1 = F1, Precision = Precision,
    detailed_results = results
  ))
}

# ============================================================================
# 3. APPLY ALL THREE METHODOLOGIES
# ============================================================================

#' Run all three methodologies on a single dataset
#'
#' @param sim_data Simulated data from simulate_pharma_batches()
#' @param variables Character vector of variable names
#'
#' @return List with results from all three methods
run_all_methods <- function(sim_data, variables) {

  # Separate phases
  phase1_data <- subset(sim_data, Phase == "Phase 1")
  phase2_data <- subset(sim_data, Phase == "Phase 2")

  results <- list()

  # -------------------------------------------------------------------------
  # METHOD 1: MCD + STATIS (Robust)
  # -------------------------------------------------------------------------
  cat("  Running MCD + STATIS (Robust)...\n")

  tryCatch({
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

    threshold_robust <- robust_p2$threshold

    # Standardize output format
    batch_stats_robust <- robust_p2$t2_stats_by_batch
    colnames(batch_stats_robust)[colnames(batch_stats_robust) == "T2_Stat"] <- "T2_Stat"

    results$robust <- list(
      phase1 = robust_p1,
      phase2 = robust_p2,
      threshold = threshold_robust,
      metrics = calculate_metrics(
        batch_stats_robust,
        phase2_data,
        threshold_robust
      )
    )
  }, error = function(e) {
    cat("    ERROR in MCD + STATIS:", e$message, "\n")
    results$robust <<- list(error = e$message)
  })

  # -------------------------------------------------------------------------
  # METHOD 2: Classical Mean/Cov + STATIS
  # -------------------------------------------------------------------------
  cat("  Running Classical + STATIS...\n")

  tryCatch({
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

    threshold_classical_statis <- qchisq(0.9973, df = length(variables))

    results$classical_statis <- list(
      phase1 = classical_statis_p1,
      phase2 = classical_statis_p2,
      threshold = threshold_classical_statis,
      metrics = calculate_metrics(
        classical_statis_p2$batch_statistics,
        phase2_data,
        threshold_classical_statis
      )
    )
  }, error = function(e) {
    cat("    ERROR in Classical + STATIS:", e$message, "\n")
    results$classical_statis <<- list(error = e$message)
  })

  # -------------------------------------------------------------------------
  # METHOD 3: Classical Hotelling T²
  # -------------------------------------------------------------------------
  cat("  Running Classical Hotelling T²...\n")

  tryCatch({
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

    results$hotelling <- list(
      phase1 = hotelling_p1,
      phase2 = hotelling_p2,
      threshold = hotelling_p1$threshold,
      metrics = calculate_metrics(
        hotelling_p2$batch_statistics,
        phase2_data,
        hotelling_p1$threshold
      )
    )
  }, error = function(e) {
    cat("    ERROR in Classical Hotelling T²:", e$message, "\n")
    results$hotelling <<- list(error = e$message)
  })

  return(results)
}

# ============================================================================
# 4. RUN BENCHMARK ACROSS ALL SCENARIOS
# ============================================================================

#' Run benchmark across all scenarios with multiple replications
#'
#' @param scenarios List of simulation scenarios
#' @param n_replications Number of replications per scenario
#' @param variables Character vector of variable names
#'
#' @return Data frame with aggregated results
run_benchmark <- function(scenarios, n_replications = 30,
                         variables = c("Concentration", "Humidity", "Dissolution", "Density")) {

  all_results <- list()

  for (scenario in scenarios) {
    cat("\n", rep("=", 70), "\n", sep = "")
    cat(scenario$name, "\n")
    cat(scenario$description, "\n")
    cat(rep("=", 70), "\n", sep = "")

    scenario_results <- list()

    for (rep in 1:n_replications) {
      cat("\nReplication", rep, "of", n_replications, "\n")

      # Simulate data
      sim_data <- simulate_pharma_batches(
        obs_per_batch = 30,
        seed = 1000 + rep,
        outlier_fraction_phase1 = scenario$outlier_fraction,
        shift_factor = scenario$shift_factor
      )

      # Run all methods
      rep_results <- run_all_methods(sim_data, variables)

      # Store results
      scenario_results[[rep]] <- rep_results
    }

    all_results[[scenario$name]] <- scenario_results
  }

  return(all_results)
}

# ============================================================================
# 5. AGGREGATE AND SUMMARIZE RESULTS
# ============================================================================

#' Aggregate metrics across replications
#'
#' @param benchmark_results Output from run_benchmark()
#'
#' @return Data frame with mean and SD of metrics
aggregate_results <- function(benchmark_results) {

  summary_df <- data.frame()

  for (scenario_name in names(benchmark_results)) {
    scenario_results <- benchmark_results[[scenario_name]]

    for (method in c("robust", "classical_statis", "hotelling")) {

      # Extract metrics from all replications
      metrics_list <- lapply(scenario_results, function(rep) {
        if (!is.null(rep[[method]]$metrics)) {
          return(rep[[method]]$metrics[c("TPR", "TNR", "FPR", "FNR", "Accuracy", "F1")])
        } else {
          return(NULL)
        }
      })

      # Remove NULL entries
      metrics_list <- metrics_list[!sapply(metrics_list, is.null)]

      if (length(metrics_list) > 0) {
        # Calculate mean and SD
        metrics_df <- do.call(rbind, lapply(metrics_list, as.data.frame))

        mean_metrics <- colMeans(metrics_df, na.rm = TRUE)
        sd_metrics <- apply(metrics_df, 2, sd, na.rm = TRUE)

        summary_row <- data.frame(
          Scenario = scenario_name,
          Method = method,
          TPR_mean = mean_metrics["TPR"],
          TPR_sd = sd_metrics["TPR"],
          FPR_mean = mean_metrics["FPR"],
          FPR_sd = sd_metrics["FPR"],
          Accuracy_mean = mean_metrics["Accuracy"],
          Accuracy_sd = sd_metrics["Accuracy"],
          F1_mean = mean_metrics["F1"],
          F1_sd = sd_metrics["F1"]
        )

        summary_df <- rbind(summary_df, summary_row)
      }
    }
  }

  return(summary_df)
}

# ============================================================================
# 6. VISUALIZATION FUNCTIONS
# ============================================================================

#' Plot comparison of methods across scenarios
#'
#' @param summary_df Output from aggregate_results()
#' @param metric Character. Metric to plot ("TPR", "FPR", "Accuracy", "F1")
#'
#' @return ggplot object
plot_comparison <- function(summary_df, metric = "TPR") {

  mean_col <- paste0(metric, "_mean")
  sd_col <- paste0(metric, "_sd")

  summary_df$Method <- factor(summary_df$Method,
                               levels = c("robust", "classical_statis", "hotelling"),
                               labels = c("MCD + STATIS", "Classical + STATIS", "Hotelling T²"))

  p <- ggplot(summary_df, aes(x = Scenario, y = .data[[mean_col]],
                              fill = Method, group = Method)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]],
                      ymax = .data[[mean_col]] + .data[[sd_col]]),
                  position = position_dodge(width = 0.8), width = 0.25) +
    scale_fill_manual(values = c("MCD + STATIS" = "#1f77b4",
                                  "Classical + STATIS" = "#ff7f0e",
                                  "Hotelling T²" = "#2ca02c")) +
    labs(
      title = paste("Comparison of Methods -", metric),
      x = "Scenario",
      y = paste(metric, "(mean ± SD)"),
      fill = "Method"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold")
    )

  return(p)
}

# ============================================================================
# 7. MAIN EXECUTION
# ============================================================================

#' Main function to run complete benchmark
main_benchmark <- function(n_replications = 30, save_results = TRUE) {

  cat("\n")
  cat("╔════════════════════════════════════════════════════════════════════╗\n")
  cat("║  COMPREHENSIVE BENCHMARK: ROBUST vs CLASSICAL CONTROL CHARTS      ║\n")
  cat("╚════════════════════════════════════════════════════════════════════╝\n")
  cat("\n")

  # Run benchmark
  cat("Running benchmark with", n_replications, "replications per scenario...\n")
  benchmark_results <- run_benchmark(scenarios, n_replications = n_replications)

  # Aggregate results
  cat("\nAggregating results...\n")
  summary_df <- aggregate_results(benchmark_results)

  # Print summary table
  cat("\n")
  cat("╔════════════════════════════════════════════════════════════════════╗\n")
  cat("║  SUMMARY RESULTS                                                   ║\n")
  cat("╚════════════════════════════════════════════════════════════════════╝\n")
  print(summary_df, row.names = FALSE)

  # Generate plots
  cat("\nGenerating plots...\n")
  p1 <- plot_comparison(summary_df, "TPR")
  p2 <- plot_comparison(summary_df, "FPR")
  p3 <- plot_comparison(summary_df, "Accuracy")
  p4 <- plot_comparison(summary_df, "F1")

  # Save results
  if (save_results) {
    output_dir <- "inst/validation/results"
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    saveRDS(benchmark_results, file.path(output_dir, "benchmark_results.rds"))
    write.csv(summary_df, file.path(output_dir, "summary_results.csv"), row.names = FALSE)

    ggsave(file.path(output_dir, "comparison_TPR.png"), p1, width = 12, height = 8)
    ggsave(file.path(output_dir, "comparison_FPR.png"), p2, width = 12, height = 8)
    ggsave(file.path(output_dir, "comparison_Accuracy.png"), p3, width = 12, height = 8)
    ggsave(file.path(output_dir, "comparison_F1.png"), p4, width = 12, height = 8)

    cat("\nResults saved to:", output_dir, "\n")
  }

  return(list(
    benchmark_results = benchmark_results,
    summary = summary_df,
    plots = list(TPR = p1, FPR = p2, Accuracy = p3, F1 = p4)
  ))
}

# ============================================================================
# QUICK START EXAMPLE
# ============================================================================

# Uncomment to run:
# results <- main_benchmark(n_replications = 30, save_results = TRUE)
# print(results$summary)
# results$plots$TPR
# results$plots$Accuracy
