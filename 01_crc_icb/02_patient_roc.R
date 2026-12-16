# Compare patient-level ROC curves for TSES and its components.

patient_tses <- readRDS("patient_tses.rds")

antigen_col <- intersect(
  c("mean_Antigen_Dispaly", "mean_Antigen_Processing_Presentation_Zavg"),
  names(patient_tses)
)
if (!length(antigen_col)) stop("Antigen processing/presentation score is missing.")

titles <- setNames(
  c("TSES Prediction of ICB CR vs non-CR",
    "MHC I: CR vs non-CR",
    "MHC II: CR vs non-CR",
    "Antigen processing: CR vs non-CR",
    "Chemotaxis: CR vs non-CR",
    "Inflammation: CR vs non-CR",
    "Antigen_Dispaly"),
  c("mean_TSES", "mean_MHC_I_Z", "mean_MHC_II_Z",
    "mean_Antigen_Processing_Z", "mean_Chemotaxis_Z",
    "mean_Inflammation_Z", antigen_col[1L])
)

missing_cols <- setdiff(c("Response", names(titles)), names(patient_tses))
if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))

response <- trimws(as.character(patient_tses$Response))
group <- factor(ifelse(response == "CR", "CR", "Non-CR"),
                levels = c("Non-CR", "CR"))
group[!nzchar(response)] <- NA

out_dir <- file.path(getwd(), "ROC_patient_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

roc_results <- lapply(names(titles), function(metric) {
  score <- patient_tses[[metric]]
  if (!is.numeric(score)) stop(metric, " must be numeric.")
  keep <- !is.na(group) & is.finite(score)
  counts <- table(group[keep])
  if (any(counts == 0L)) stop(metric, " needs both CR and non-CR observations.")

  roc_obj <- pROC::roc(group[keep], score[keep],
                       levels = c("Non-CR", "CR"),
                       direction = "auto", quiet = TRUE)

  best <- pROC::coords(
    roc_obj, "best", best.method = "youden",
    ret = c("threshold", "specificity", "sensitivity")
  )

  grDevices::pdf(file.path(out_dir, paste0(metric, "_ROC.pdf")),
                 width = 4, height = 3.8)
  tryCatch(
    plot(roc_obj, print.auc = TRUE, main = titles[[metric]]),
    finally = grDevices::dev.off()
  )

  auc_row <- data.frame(
    metric = metric,
    AUC = as.numeric(pROC::auc(roc_obj)),
    n_CR = unname(counts["CR"]),
    n_non_CR = unname(counts["Non-CR"]),
    higher_scores_predict_CR = roc_obj$direction == "<"
  )
  best_rows <- data.frame(metric = metric, best,
                          higher_scores_predict_CR = auc_row$higher_scores_predict_CR)
  list(roc = roc_obj, auc = auc_row, best = best_rows)
})
names(roc_results) <- names(titles)

roc_objects <- lapply(roc_results, "[[", "roc")
auc_results <- do.call(rbind, unname(lapply(roc_results, "[[", "auc")))
best_coords <- do.call(rbind, unname(lapply(roc_results, "[[", "best")))

print(auc_results, row.names = FALSE, digits = 3)
print(best_coords, row.names = FALSE, digits = 3)
write.csv(auc_results, file.path(out_dir, "ROC_AUC_summary.csv"), row.names = FALSE)
write.csv(best_coords, file.path(out_dir, "ROC_best_thresholds.csv"), row.names = FALSE)
