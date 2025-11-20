#' Simulate Pharmaceutical Manufacturing Batches with Random Outliers
#'
#' Simulates pharmaceutical manufacturing batches across two phases with realistic
#' batch-to-batch variability. Phase 1 batches are under control but may contain
#' random outlier observations. Phase 2 includes under-control and out-of-control batches.
#'
#' @param obs_per_batch Integer. Number of observations per batch. Default is 30.
#' @param seed Optional integer. Random seed for reproducibility.
#' @param outlier_fraction_phase1 Numeric. Fraction of observations in Phase 1 to
#'   contaminate with outliers (default = 0.10 for 10%).
#' @param shift_factor Numeric. Multiplier for Phase 2 out-of-control shift magnitude
#'   (default = 1.0).
#'
#' @return A data frame with observations containing:
#' \describe{
#'   \item{Batch}{Factor. Batch identifier (Batch_1 to Batch_15)}
#'   \item{Phase}{Factor. "Phase 1" or "Phase 2"}
#'   \item{Status}{Factor. "Under Control" or "Out of Control"}
#'   \item{Outlier}{Logical. TRUE if observation is a planted outlier}
#'   \item{Concentration, Humidity, Dissolution, Density}{Numeric quality variables (standardized names for consistency)}
#' }
#'
#' @export
#' @importFrom MASS mvrnorm
#' @importFrom dplyr bind_rows
#' @importFrom stats rnorm
#' @importFrom Matrix nearPD
#'
#' @examples
#' \dontrun{
#' # Baseline: No outliers
#' data_clean <- simulate_pharma_batches(seed = 123, outlier_fraction_phase1 = 0.00)
#'
#' # Realistic scenario: 10% outliers in Phase 1
#' data_realistic <- simulate_pharma_batches(seed = 123, outlier_fraction_phase1 = 0.10)
#'
#' # Stress test: 20% outliers + increased shift
#' data_stress <- simulate_pharma_batches(seed = 123, outlier_fraction_phase1 = 0.20, shift_factor = 1.5)
#' }
simulate_pharma_batches <- function(obs_per_batch = 30,
                                    seed = 780,
                                    outlier_fraction_phase1 = 0.10,
                                    shift_factor = 1.0) {

  if (!is.null(seed)) set.seed(seed)

  # =======================================================================
  # REFERENCE PARAMETERS
  # =======================================================================

  mu_control <- c(98, 2.5, 300, 0.5)
  sigma_control <- matrix(c(
    2.0,   0.2,  -5.0,  0.1,
    0.2,   0.5,  -2.0,  0.05,
    -5.0,  -2.0,  30.0, -0.5,
    0.1,   0.05, -0.5,  0.02
  ), nrow = 4, byrow = TRUE)

  outlier_sd <- c(100, 15, 500, 5)

  # =======================================================================
  # PHASE 1: 10 BATCHES
  # =======================================================================

  batches_phase1 <- dplyr::bind_rows(lapply(1:10, function(batch) {

    mu_b <- mu_control + stats::rnorm(4, 0, c(0.05, 0.006, 0.5, 0.002))

    noise <- matrix(stats::rnorm(16, 0, 0.05), nrow = 4)
    sigma_b_raw <- sigma_control + (noise + t(noise)) / 2
    diag(sigma_b_raw) <- pmax(diag(sigma_b_raw), 1e-4)
    sigma_b <- as.matrix(Matrix::nearPD(sigma_b_raw, corr = FALSE)$mat)

    data_b <- MASS::mvrnorm(obs_per_batch, mu_b, sigma_b)

    data.frame(
      Batch   = paste0("Batch_", batch),
      Phase   = "Phase 1",
      Status  = "Under Control",
      Outlier = FALSE,
      Concentration = data_b[, 1],
      Humidity      = data_b[, 2],
      Dissolution   = data_b[, 3],
      Density       = data_b[, 4],
      stringsAsFactors = FALSE
    )
  }))

  # Add outliers to Phase 1
  if (outlier_fraction_phase1 > 0) {
    n_total_phase1 <- nrow(batches_phase1)
    n_outliers_global <- ceiling(n_total_phase1 * outlier_fraction_phase1)
    idx_outliers_global <- sample(1:n_total_phase1, n_outliers_global, replace = FALSE)

    outlier_noise <- matrix(
      stats::rnorm(n_outliers_global * 4, mean = 0, sd = rep(outlier_sd, each = n_outliers_global)),
      ncol = 4,
      byrow = FALSE
    )

    vars_cols <- c("Concentration", "Humidity", "Dissolution", "Density")
    batches_phase1[idx_outliers_global, vars_cols] <-
      batches_phase1[idx_outliers_global, vars_cols] + outlier_noise

    batches_phase1$Outlier[idx_outliers_global] <- TRUE
  }

  # =======================================================================
  # PHASE 2: UNDER CONTROL (11-12)
  # =======================================================================

  control_phase2 <- dplyr::bind_rows(lapply(11:12, function(batch) {
    clean_data <- MASS::mvrnorm(obs_per_batch, mu_control, sigma_control)
    data.frame(
      Batch   = paste0("Batch_", batch),
      Phase   = "Phase 2",
      Status  = "Under Control",
      Outlier = FALSE,
      Concentration = clean_data[, 1],
      Humidity      = clean_data[, 2],
      Dissolution   = clean_data[, 3],
      Density       = clean_data[, 4],
      stringsAsFactors = FALSE
    )
  }))

  # =======================================================================
  # PHASE 2: OUT OF CONTROL (13-15)
  # =======================================================================

  base_shift <- c(1, 0.3, 5, 0.3)
  shift_vec <- base_shift * shift_factor

  mu_out_phase2 <- mu_control + shift_vec
  sigma_out_phase2 <- sigma_control * 1.2

  out_phase2 <- dplyr::bind_rows(lapply(13:15, function(batch) {
    out_data <- MASS::mvrnorm(obs_per_batch, mu_out_phase2, sigma_out_phase2)
    data.frame(
      Batch   = paste0("Batch_", batch),
      Phase   = "Phase 2",
      Status  = "Out of Control",
      Outlier = FALSE,
      Concentration = out_data[, 1],
      Humidity      = out_data[, 2],
      Dissolution   = out_data[, 3],
      Density       = out_data[, 4],
      stringsAsFactors = FALSE
    )
  }))

  # =======================================================================
  # ASSEMBLY
  # =======================================================================

  sim_batches <- dplyr::bind_rows(batches_phase1, control_phase2, out_phase2)

  sim_batches$Batch  <- factor(sim_batches$Batch)
  sim_batches$Status <- factor(sim_batches$Status,
                               levels = c("Under Control", "Out of Control"))
  sim_batches$Phase  <- factor(sim_batches$Phase,
                               levels = c("Phase 1", "Phase 2"))

  return(sim_batches)
}
