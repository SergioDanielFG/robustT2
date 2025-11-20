# Validation Framework for robustT2 Package

## Overview

This validation framework provides a comprehensive comparison of three multivariate control chart methodologies for pharmaceutical batch monitoring:

1. **MCD + STATIS (Robust)** - Uses Minimum Covariance Determinant (MCD) estimators with STATIS Dual framework
2. **Classical Mean/Cov + STATIS** - Uses classical mean and covariance estimators with STATIS Dual framework
3. **Classical Hotelling T²** - Traditional Hotelling T² control chart

## Purpose

The validation framework tests:
- **Robustness**: How well each method handles outlier contamination in Phase 1
- **Sensitivity**: Ability to detect out-of-control batches in Phase 2 (True Positive Rate)
- **Specificity**: Ability to not flag under-control batches (True Negative Rate)
- **Overall Performance**: Accuracy, F1-score, and other metrics

## Files

- **`benchmark_methods.R`**: Main benchmarking script with all functions
- **`quick_test.R`**: Quick validation with reduced replications (for testing)
- **`README.md`**: This documentation file

## How to Run

### Quick Test (5 replications)

```r
source("inst/validation/quick_test.R")
```

This will run a quick validation with 5 replications per scenario and display results.

### Full Benchmark (30 replications)

```r
# Load the benchmark script
source("inst/validation/benchmark_methods.R")

# Run full benchmark
results <- main_benchmark(n_replications = 30, save_results = TRUE)

# View summary table
print(results$summary)

# View plots
results$plots$TPR        # Sensitivity (True Positive Rate)
results$plots$FPR        # False Positive Rate
results$plots$Accuracy   # Overall accuracy
results$plots$F1         # F1 score
```

Results are automatically saved to `inst/validation/results/`.

## Simulation Scenarios

The benchmark tests 6 different scenarios:

| Scenario | Outlier % (Phase 1) | Shift Factor (Phase 2) | Description |
|----------|---------------------|------------------------|-------------|
| 1 | 0% | 1.0 | Clean baseline |
| 2 | 5% | 1.0 | Mild contamination |
| 3 | 10% | 1.0 | Moderate contamination |
| 4 | 20% | 1.0 | High contamination |
| 5 | 10% | 1.5 | Moderate contamination + strong shift |
| 6 | 20% | 0.5 | High contamination + weak shift |

## Performance Metrics

For each method and scenario, we calculate:

- **TPR (True Positive Rate / Sensitivity)**: Proportion of out-of-control batches correctly detected
- **FPR (False Positive Rate)**: Proportion of under-control batches incorrectly flagged
- **TNR (True Negative Rate / Specificity)**: Proportion of under-control batches correctly accepted
- **FNR (False Negative Rate)**: Proportion of out-of-control batches missed
- **Accuracy**: Overall proportion of correct classifications
- **F1 Score**: Harmonic mean of precision and recall
- **Precision**: Proportion of flagged batches that are truly out-of-control

## Expected Results

Based on statistical theory:

### Clean Data (0% outliers)
All three methods should perform similarly with high TPR and low FPR.

### Contaminated Data (5-20% outliers)
- **MCD + STATIS**: Should maintain high TPR and low FPR (robust to outliers)
- **Classical + STATIS**: Performance degradation with increasing contamination
- **Hotelling T²**: Most sensitive to outliers, significant performance degradation

### Key Comparisons

1. **Robustness**: MCD + STATIS > Classical + STATIS > Hotelling T²
2. **Computational Cost**: Hotelling T² < Classical + STATIS < MCD + STATIS
3. **Complexity**: Hotelling T² (simple) < STATIS methods (moderate complexity)

## Interpreting Results

### High TPR (> 0.90)
Good sensitivity - method detects most out-of-control batches

### Low FPR (< 0.10)
Good specificity - method rarely flags good batches as bad

### High Accuracy (> 0.85)
Good overall performance

### Trade-offs
- Robust methods may have slightly lower TPR in clean scenarios
- Classical methods may have inflated FPR in contaminated scenarios
- The goal is to find the method with best **balance** across scenarios

## Statistical Validation Checklist

- [x] Simulation function with controlled outlier contamination
- [x] Multiple replication runs (30) for statistical reliability
- [x] Multiple scenarios testing different contamination levels
- [x] Comprehensive performance metrics (TPR, FPR, Accuracy, F1)
- [x] Visualization of results
- [x] Comparison with established baseline (Hotelling T²)
- [x] Documentation of methodology

## References

1. Lavit et al. (1994). The ACT (STATIS method). Computational Statistics & Data Analysis.
2. Rousseeuw & Van Driessen (1999). A Fast Algorithm for the Minimum Covariance Determinant Estimator. Technometrics.
3. Montgomery (2009). Introduction to Statistical Quality Control. Wiley.

## Contact

For questions or issues, please contact:
- Sergio Daniel Frutos Galarza (sergio_dan88@hotmail.com)
