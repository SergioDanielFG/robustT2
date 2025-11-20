#' Classical STATIS Dual - Phase 1 (Under Control Batches)
#'
#' Applies the Classical STATIS Dual methodology to Phase 1 data (under control batches),
#' using classical batch-wise standardization (mean and standard deviation).
#' Covariance matrices are estimated using classical methods (sample covariance)
#' and used directly (without trace normalization) to construct the compromise matrix.
#'
#' @param data A data frame containing the process data with batch information.
#' @param variables Character vector with the names of the variables to be used in the analysis.
#'
#' @return A list containing:
#' \describe{
#'   \item{compromise_matrix}{Classical compromise matrix (without trace normalization)}
#'   \item{global_center}{Global classical center of the batches}
#'   \item{batch_statistics}{Data frame with Batch, T2_Stat (Hotelling-type classical statistic), and Weight}
#'   \item{batch_means}{List of means per batch and variable}
#'   \item{batch_sds}{List of standard deviations per batch and variable}
#'   \item{global_means}{Global means per variable (for use in Phase 2)}
#'   \item{global_sds}{Global standard deviations per variable}
#'   \item{classical_means}{List of classical centers of each batch}
#'   \item{standardized_data}{Data set standardized batch by batch}
#'   \item{classical_covariances}{List of classical covariance matrices per batch}
#'   \item{similarity_matrix}{Hilbert-Schmidt similarity matrix between batches}
#'   \item{statis_weights}{Weights obtained from the first eigenvector of the similarity matrix}
#'   \item{first_eigenvector}{First eigenvector of the similarity matrix (unnormalized)}
#' }
#'
#' @importFrom stats mean sd cov
#' @export
#'
#' @examples
#' # Simulate new pharmaceutical manufacturing batches
#' sim_batches <- simulate_pharma_batches()
#'
#' # Select only Phase 1 under control batches
#' phase1_data <- subset(sim_batches, Phase == "Phase 1" & Status == "Under Control")
#'
#' # Apply classical STATIS Dual methodology
#' result <- classical_statis_phase1(
#'   data = phase1_data,
#'   variables = c("Concentration", "Humidity", "Dissolution", "Density")
#' )
#'
#' # View main outputs
#' result$compromise_matrix
#' result$batch_statistics
#' result$classical_covariances
#' result$similarity_matrix
#' result$statis_weights
#' result$classical_means
classical_statis_phase1 <- function(data, variables) {
  batches <- unique(data$Batch)
  p <- length(variables)

  standardized_data <- data
  batch_means <- list()
  batch_sds <- list()

  # Batch-wise standardization using classical estimators
  for (batch in batches) {
    rows <- data$Batch == batch
    batch_data <- data[rows, variables]

    means <- apply(batch_data, 2, mean)
    sds <- apply(batch_data, 2, sd)

    batch_means[[batch]] <- means
    batch_sds[[batch]] <- sds

    for (var in variables) {
      standardized_data[rows, var] <- (data[rows, var] - means[var]) / sds[var]
    }
  }

  # Compute classical covariance matrices
  cov_matrices <- list()
  classical_means <- list()

  for (batch in batches) {
    subset_batch <- standardized_data[standardized_data$Batch == batch, variables]
    if (nrow(subset_batch) <= p) next

    cov_matrices[[batch]] <- cov(subset_batch)
    classical_means[[batch]] <- colMeans(subset_batch)
  }

  valid_batches <- names(classical_means)
  cov_matrices <- cov_matrices[valid_batches]
  classical_means <- classical_means[valid_batches]
  k_valid <- length(valid_batches)

  message("Valid batches used for compromise construction: ", paste(valid_batches, collapse = ", "))

  # Hilbert-Schmidt similarity matrix
  S <- matrix(0, nrow = k_valid, ncol = k_valid)
  for (i in seq_len(k_valid)) {
    for (j in seq_len(k_valid)) {
      S[i, j] <- sum(cov_matrices[[i]] * cov_matrices[[j]])
    }
  }

  # First eigenvector and weights
  eig <- eigen(S)
  first_eigenvector <- eig$vectors[, 1]
  weights <- first_eigenvector / sum(first_eigenvector)
  names(first_eigenvector) <- valid_batches
  names(weights) <- valid_batches

  # Compromise matrix
  compromise_matrix <- Reduce("+", Map(function(w, mat) w * mat, weights, cov_matrices))
  global_center <- Reduce("+", Map(function(w, mu) w * mu, weights, classical_means))

  # Batch statistics
  batch_stats <- data.frame(Batch = character(), T2_Stat = numeric(), Weight = numeric())
  for (batch in valid_batches) {
    n_b <- sum(data$Batch == batch)
    x_b <- classical_means[[batch]]
    diff <- x_b - global_center
    T2_b <- n_b * t(diff) %*% solve(compromise_matrix) %*% diff
    batch_stats <- rbind(batch_stats, data.frame(
      Batch = batch,
      T2_Stat = as.numeric(T2_b),
      Weight = weights[batch]
    ))
  }

  global_means <- apply(data[, variables], 2, mean)
  global_sds <- apply(data[, variables], 2, sd)

  return(list(
    compromise_matrix = compromise_matrix,
    global_center = global_center,
    batch_statistics = batch_stats,
    batch_means = batch_means,
    batch_sds = batch_sds,
    global_means = global_means,
    global_sds = global_sds,
    classical_means = classical_means,
    standardized_data = standardized_data,
    similarity_matrix = S,
    classical_covariances = cov_matrices,
    statis_weights = weights,
    first_eigenvector = first_eigenvector
  ))
}


#' Classical STATIS Dual - Phase 2 (New Batches Evaluation)
#'
#' Evaluates new batches (Phase 2) using the Classical STATIS Dual framework
#' established in Phase 1. Uses classical standardization with global means and
#' standard deviations from Phase 1.
#'
#' @param new_data A data frame with new batches to be evaluated (Phase 2).
#' @param variables A character vector with the names of the quantitative variables.
#' @param compromise_matrix The compromise matrix obtained from Phase 1.
#' @param global_center The global classical center from Phase 1.
#' @param global_means Global means per variable from Phase 1.
#' @param global_sds Global standard deviations per variable from Phase 1.
#'
#' @return A list with:
#' \describe{
#'   \item{batch_statistics}{Data frame with T2_Stat for each new batch}
#'   \item{threshold}{Chi-squared control limit (0.9973 quantile)}
#'   \item{standardized_new_data}{New data standardized using Phase 1 parameters}
#' }
#'
#' @importFrom stats qchisq
#' @export
#'
#' @examples
#' \dontrun{
#' # Simulate batches
#' sim_batches <- simulate_pharma_batches()
#'
#' # Phase 1
#' phase1_data <- subset(sim_batches, Phase == "Phase 1")
#' result_p1 <- classical_statis_phase1(
#'   data = phase1_data,
#'   variables = c("Concentration", "Humidity", "Dissolution", "Density")
#' )
#'
#' # Phase 2
#' phase2_data <- subset(sim_batches, Phase == "Phase 2")
#' result_p2 <- classical_statis_phase2(
#'   new_data = phase2_data,
#'   variables = c("Concentration", "Humidity", "Dissolution", "Density"),
#'   compromise_matrix = result_p1$compromise_matrix,
#'   global_center = result_p1$global_center,
#'   global_means = result_p1$global_means,
#'   global_sds = result_p1$global_sds
#' )
#' }
classical_statis_phase2 <- function(new_data, variables, compromise_matrix,
                                    global_center, global_means, global_sds) {

  batches <- unique(new_data$Batch)
  p <- length(variables)

  # Standardize using Phase 1 global parameters
  standardized_new_data <- new_data
  for (var in variables) {
    standardized_new_data[, var] <- (new_data[, var] - global_means[var]) / global_sds[var]
  }

  # Compute T2 statistics for new batches
  batch_stats <- data.frame(Batch = character(), T2_Stat = numeric())

  for (batch in batches) {
    subset_batch <- standardized_new_data[standardized_new_data$Batch == batch, variables]
    n_b <- nrow(subset_batch)
    batch_mean <- colMeans(subset_batch)
    diff <- batch_mean - global_center
    T2_b <- n_b * t(diff) %*% solve(compromise_matrix) %*% diff
    batch_stats <- rbind(batch_stats, data.frame(
      Batch = as.character(batch),
      T2_Stat = as.numeric(T2_b)
    ))
  }

  threshold <- qchisq(0.9973, df = p)

  return(list(
    batch_statistics = batch_stats,
    threshold = threshold,
    standardized_new_data = standardized_new_data
  ))
}
