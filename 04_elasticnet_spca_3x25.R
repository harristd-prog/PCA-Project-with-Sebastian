# elasticnet sparse PCA: 3 components x 25 probes, using all GSE10072 genes
#
# All 22,283 probes are considered as candidates. The sparse-PCA algorithm then
# assigns nonzero loadings to exactly 25 probes in each of three components.
# A probe can appear in more than one component, so there may be fewer than
# 75 unique selected probes overall.


# 1. Load and check the data ---------------------------------------------------

if (!requireNamespace("elasticnet", quietly = TRUE)) {
  stop("Install elasticnet first with install.packages('elasticnet').")
}

expression_data <- readRDS("data/processed/GSE10072_expression_data.rds")
sample_data <- readRDS("data/processed/GSE10072_sample_data.rds")

stopifnot(
  ncol(expression_data) == nrow(sample_data),
  identical(colnames(expression_data), rownames(sample_data)),
  !anyNA(expression_data),
  !anyNA(sample_data$tissue_type)
)

# spca() expects observations in rows and variables in columns. The stored data
# have probes in rows and samples in columns, so transpose the matrix.
X <- t(expression_data)
group <- droplevels(sample_data$tissue_type)
group_colors <- c("Normal" = "#2C7BB6", "Tumor" = "#D7191C")

cat("Input:", nrow(X), "samples x", ncol(X), "candidate probes\n")
print(table(group))


# 2. Fit three sparse components ----------------------------------------------

# K = 3 requests SPC1, SPC2, and SPC3.
# para = rep(25, 3) requests 25 nonzero probe loadings in each component.
# sparse = "varnum" means that para is interpreted as a number of variables.
# max.iter = 20 bounds runtime. trace = TRUE prints every tenth iteration.
#
# This may still take tens of minutes because all 22,283 probes are candidates.
# Do not close R while this command is running.
set.seed(20260802)

fit_time <- system.time({
  sparse_fit_3x25 <- elasticnet::spca(
    X,
    K = 3,
    para = rep(25, 3),
    type = "predictor",
    sparse = "varnum",
    lambda = 1e-6,
    max.iter = 20,
    eps.conv = 0.001,
    trace = TRUE
  )
})

cat("\nSparse-PCA fitting time:\n")
print(fit_time)


# 3. Save the expensive result immediately -----------------------------------

# Saving the fitted object means plots and tables can be recreated later without
# repeating sparse PCA. This happens before any plotting or interpretation code.
dir.create("results", showWarnings = FALSE)

saveRDS(
  sparse_fit_3x25,
  "results/all_genes_elasticnet_spca_3x25.rds"
)

cat("Saved model to results/all_genes_elasticnet_spca_3x25.rds\n")


# 4. Calculate sample scores ---------------------------------------------------

# elasticnet::spca() returns gene loadings but no $x score matrix. Reconstruct
# sample scores using the same centering performed internally by spca():
#
#     sample scores = centered expression matrix %*% sparse loadings
X_centered <- scale(X, center = TRUE, scale = FALSE)
sparse_scores_3x25 <- X_centered %*% sparse_fit_3x25$loadings

stopifnot(all(is.finite(sparse_scores_3x25)))

# Save scores separately for convenient use in an R Markdown report.
saveRDS(
  sparse_scores_3x25,
  "results/all_genes_elasticnet_spca_3x25_scores.rds"
)


# 5. Numerical summaries -------------------------------------------------------

# $pev contains proportions, so multiply by 100 to report percentages.
component_pve_percent <- 100 * sparse_fit_3x25$pev
nonzero_per_component <- colSums(
  abs(sparse_fit_3x25$loadings) > 1e-10
)

# Tissue type was not used to fit sparse PCA. This correlation is calculated
# afterward to interpret whether an unsupervised component separates the groups.
tumor_indicator <- as.integer(group == "Tumor")
group_correlations <- cor(sparse_scores_3x25, tumor_indicator)

summary_table <- data.frame(
  component = paste0("SPC", 1:3),
  variance_explained_percent = round(component_pve_percent, 4),
  correlation_with_tumor = round(group_correlations, 3),
  nonzero_probes = nonzero_per_component
)

cat("\nSparse-PCA summary\n")
print(summary_table, row.names = FALSE)
cat("Combined variance explained by SPC1-SPC3 (%):",
    round(sum(component_pve_percent), 4), "\n")

# Interpretation guidance:
# - Larger absolute correlation means stronger Normal/Tumor separation.
# - Correlation signs are arbitrary because an entire component may be reversed.
# - Sparse PCA normally explains less variance than ordinary PCA because almost
#   all probe loadings are forced to zero.
# - A strong tissue correlation does not establish out-of-sample prediction.


# 6. Score plots ---------------------------------------------------------------

# Save plots directly as PNG files. This avoids RStudio plot-pane errors and
# creates image files that can be inserted into an R Markdown report.

png(
  "results/spca_3x25_PC1_PC2.png",
  width = 1200,
  height = 900,
  res = 150
)

plot(
  sparse_scores_3x25[, 1],
  sparse_scores_3x25[, 2],
  col = group_colors[as.character(group)],
  pch = 19,
  xlab = sprintf(
    "SPC1 (%.3f%% variance)",
    component_pve_percent[1]
  ),
  ylab = sprintf(
    "SPC2 (%.3f%% variance)",
    component_pve_percent[2]
  ),
  main = "Sparse PCA: SPC1 versus SPC2 (25 probes each)"
)

legend(
  "topright",
  legend = names(group_colors),
  col = group_colors,
  pch = 19,
  bty = "n"
)

dev.off()


png(
  "results/spca_3x25_PC1_PC3.png",
  width = 1200,
  height = 900,
  res = 150
)

plot(
  sparse_scores_3x25[, 1],
  sparse_scores_3x25[, 3],
  col = group_colors[as.character(group)],
  pch = 19,
  xlab = sprintf(
    "SPC1 (%.3f%% variance)",
    component_pve_percent[1]
  ),
  ylab = sprintf(
    "SPC3 (%.3f%% variance)",
    component_pve_percent[3]
  ),
  main = "Sparse PCA: SPC1 versus SPC3 (25 probes each)"
)

legend(
  "topright",
  legend = names(group_colors),
  col = group_colors,
  pch = 19,
  bty = "n"
)

dev.off()


# 7. Extract and save selected probes -----------------------------------------

selected_probe_tables <- vector("list", 3)

for (component in 1:3) {
  nonzero <- which(abs(sparse_fit_3x25$loadings[, component]) > 1e-10)

  selected <- data.frame(
    component = paste0("SPC", component),
    probe_id = colnames(X)[nonzero],
    loading = sparse_fit_3x25$loadings[nonzero, component]
  )

  # Sort by absolute magnitude because both large positive and large negative
  # loadings can be important. The sign only indicates direction on the axis.
  selected <- selected[order(abs(selected$loading), decreasing = TRUE), ]
  selected_probe_tables[[component]] <- selected

  cat("\nProbes selected for SPC", component, "\n")
  print(selected, row.names = FALSE)
}

all_selected_probes <- do.call(rbind, selected_probe_tables)

# CSV is convenient for inspecting the result outside R and for adding gene
# annotations later. Probe IDs are not yet human-readable gene symbols.
write.csv(
  all_selected_probes,
  "results/all_genes_elasticnet_spca_3x25_selected_probes.csv",
  row.names = FALSE
)

cat("\nSaved scores and selected-probe table in the results directory.\n")
