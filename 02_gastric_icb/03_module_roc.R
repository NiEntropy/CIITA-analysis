# Check module scores against the gastric cohort results and export ROC curves.

# Reproduce the Kim 2018 gastric cohort module ROC curves.
# Requires pROC and ggplot2.
local({
  cohort_dir <- Sys.getenv(
    "KIM2018_COHORT_DIR",
    getwd()
  )
  original_dir <- file.path(cohort_dir, "TSES_26")
  out_dir <- file.path(original_dir, "Module_ROC")

  # 02_score_tses.R uses matching baseline expression and clinical data.
  data <- new.env(parent = emptyenv())
  load(file.path(cohort_dir, "R1_EXP_MD.RDATA"), envir = data)
  expr_mat <- t(data$exp)
  md <- data$md
  stopifnot(!anyDuplicated(rownames(expr_mat)), !anyDuplicated(md$patient))

  modules <- list(
    MHC_I = c("TAP1", "TAP2", "PSMB8", "PSMB9"),
    MHC_II = c("HLA-DPA1", "HLA-DRA", "CD74"),
    Antigen_Processing = c("CALR", "CANX", "PDIA3", "ERAP2", "HSPA5"),
    Chemotaxis = c("CXCL9", "CXCL11", "CCL5"),
    Inflammation = c("STAT1", "IRF1", "IFI16", "ISG15", "GBP1", "JAK1")
  )
  genes_used <- lapply(modules, intersect, y = colnames(expr_mat))
  if (any(lengths(genes_used) == 0L)) stop("A module has no matching genes.")
  scores <- vapply(genes_used, function(genes) {
    rowMeans(expr_mat[, genes, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(expr_mat)))
  rownames(scores) <- rownames(expr_mat)
  scores_z <- scale(scores)

  # Match the original join and score TSES on the same five Z-scored modules.
  match_expr <- match(md$patient, rownames(scores))
  matched <- !is.na(match_expr)
  final_scores <- data.frame(
    patient = md$patient[matched],
    Response = md$Response[matched],
    scores[match_expr[matched], , drop = FALSE],
    TSES = rowMeans(scores_z, na.rm = TRUE)[match_expr[matched]],
    Antigen_Dispaly = rowMeans(
      scores_z[, c("MHC_I", "MHC_II", "Antigen_Processing"), drop = FALSE]
    )[match_expr[matched]],
    row.names = NULL
  )

  # Reconcile each original score and outcome against the saved TSES analysis.
  original <- read.csv(file.path(original_dir, "Gastric_TSES_Final_Results.csv"))
  stopifnot(!anyDuplicated(original$patient), setequal(final_scores$patient, original$patient))
  original <- original[match(final_scores$patient, original$patient), ]
  for (name in c("Response", names(modules), "TSES")) {
    if (!isTRUE(all.equal(final_scores[[name]], original[[name]], tolerance = 1e-12))) {
      stop("Recomputed values differ from the original table for ", name)
    }
  }
  stopifnot(all(final_scores$Response %in% c(0, 1)))

  # Original ROC settings: response = 1, higher scores predict response.
  metrics <- c("Antigen_Dispaly", "Inflammation", "Chemotaxis", "TSES")
  roc_curves <- setNames(lapply(metrics, function(metric) {
    score <- final_scores[[metric]]
    if (any(!is.finite(score))) stop("Non-finite scores for ", metric)
    pROC::roc(final_scores$Response, score, levels = c(0, 1), direction = "<", quiet = TRUE)
  }), metrics)

  summary <- do.call(rbind, lapply(metrics, function(metric) {
    curve <- roc_curves[[metric]]
    ci <- as.numeric(pROC::ci.auc(curve, method = "delong"))
    data.frame(
      metric = metric,
      auc = as.numeric(pROC::auc(curve)),
      ci_lower = ci[1L],
      ci_upper = ci[3L],
      n_responder = length(curve$cases),
      n_non_responder = length(curve$controls)
    )
  }))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary, file.path(out_dir, "Gastric_Module_ROC_AUC.csv"), row.names = FALSE)

  for (metric in setdiff(metrics, "TSES")) {
    curve <- roc_curves[[metric]]
    figure <- pROC::ggroc(curve, color = "#E64B35", linewidth = 1.2) +
      ggplot2::geom_abline(slope = 1, intercept = 1, linetype = "dashed", color = "grey") +
      ggplot2::annotate("text", x = 0.3, y = 0.2,
                        label = sprintf("AUC = %.3f", as.numeric(pROC::auc(curve))),
                        size = 6, fontface = "bold") +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::labs(title = paste("ROC:", metric))
    ggplot2::ggsave(file.path(out_dir, paste0("Gastric_ROC_", metric, ".pdf")),
                    figure, width = 5, height = 5, device = grDevices::pdf)
  }

  print(summary, row.names = FALSE, digits = 4)
  print(lengths(genes_used))
})
