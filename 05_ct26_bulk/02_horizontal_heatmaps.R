# Draw CT26 module heatmaps side by side and audit the matched genes.

exp <- readRDS("expression.rds")

# CT26-CIITA OE vs NC: three immune-module heatmaps

#   exp: genes in rows; OE1/OE2/OE3/NC1/NC2/NC3 in columns
# Output:
#   plot_20250625/TSES_modules/

#     module_gene_audit.csv

if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  stop("Package 'ComplexHeatmap' is required. Install it with BiocManager::install('ComplexHeatmap').")
}
if (!requireNamespace("circlize", quietly = TRUE)) {
  stop("Package 'circlize' is required. Install it with install.packages('circlize').")
}

# 1. Parameters

# NC is placed on the left and CIITA OE on the right.
# To retain the input order, change this vector to OE1-3 followed by NC1-3.
sample_order <- c("NC1", "NC2", "NC3", "OE1", "OE2", "OE3")

# The default assumes linear normalized expression.
# Change to TRUE only when exp has already been log2 transformed.
already_log2 <- FALSE

# All panels share the same fixed colour scale. Values outside this range
# are clipped so that colours remain directly comparable across modules.
z_limit <- 2

module_genes <- list(
  `Antigen presentation` = c(
    "H2-Aa", "H2-Ab1", "H2-Eb1",
    "H2-DMa", "H2-DMb1", "H2-DMb2", "Cd74",
    "H2-K1", "H2-D1", "B2m", "Tap1", "Psmb9", "Nlrc5"
  ),
  `Immune recruitment` = c(
    "Cxcl10", "Ccl5", "Ccl7", "Ccl20", "Ccl2", "Ccl9"
  ),
  `Immune activation` = c(
    "Stat1", "Irf7", "Isg15", "Rsad2", "Ifit1", "Ifit3",
    "Oas1a", "Bst2", "Gbp2", "Gbp3", "Gbp4", "Zbp1"
  )
)

file_stem <- c(
  `Antigen presentation` = "antigen_presentation",
  `Immune recruitment`   = "immune_recruitment",
  `Immune activation`    = "immune_activation"
)

out_dir <- file.path("plot_20250625", "TSES_modules")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Validate and prepare exp

# exp is also the name of a base R function, so check only .GlobalEnv.
if (!exists("exp", envir = .GlobalEnv, inherits = FALSE)) {
  stop("Object 'exp' was not found. It must be a gene-by-sample expression matrix/data.frame.")
}

exp_mat <- as.matrix(get("exp", envir = .GlobalEnv, inherits = FALSE))

if (!is.numeric(exp_mat)) {
  stop("All columns of exp must be numeric; gene symbols should be stored as row names.")
}
if (is.null(rownames(exp_mat)) ||
    identical(rownames(exp_mat), as.character(seq_len(nrow(exp_mat))))) {
  stop("exp must use gene symbols as row names.")
}

rownames(exp_mat) <- trimws(rownames(exp_mat))
if (anyNA(rownames(exp_mat)) || any(!nzchar(rownames(exp_mat)))) {
  stop("exp contains blank or missing gene row names.")
}
if (is.null(colnames(exp_mat))) {
  stop("exp must have sample names as column names.")
}
if (anyDuplicated(colnames(exp_mat))) {
  stop("exp contains duplicated sample column names; make them unique before plotting.")
}
if (anyNA(exp_mat) || any(!is.finite(exp_mat))) {
  stop("exp contains NA, Inf, or -Inf values; clean them before drawing the heatmaps.")
}

missing_samples <- setdiff(sample_order, colnames(exp_mat))
if (length(missing_samples) > 0L) {
  stop("Missing required samples in exp: ", paste(missing_samples, collapse = ", "))
}

# Average duplicate gene-symbol rows. This is preferable to silently keeping
# only the first row or creating artificial names with make.unique().
if (anyDuplicated(rownames(exp_mat))) {
  original_names <- rownames(exp_mat)
  duplicated_genes <- unique(original_names[duplicated(original_names)])
  gene_levels <- unique(original_names)
  group_id <- match(original_names, gene_levels)

  exp_mat <- rowsum(exp_mat, group = group_id, reorder = FALSE)
  exp_mat <- sweep(
    exp_mat,
    MARGIN = 1,
    STATS = tabulate(group_id, nbins = length(gene_levels)),
    FUN = "/"
  )
  rownames(exp_mat) <- gene_levels

  warning(
    "Duplicate gene rows were averaged: ",
    paste(duplicated_genes, collapse = ", "),
    call. = FALSE
  )
}

exp_mat <- exp_mat[, sample_order, drop = FALSE]

if (!already_log2 && any(exp_mat < 0)) {
  stop("Negative values were found. If exp is already log2 transformed, set already_log2 <- TRUE.")
}

# 3. Resolve genes and compute row Z-scores

prepare_module <- function(module_name, requested_genes, x) {
  requested_genes <- unique(trimws(requested_genes))
  available_genes <- rownames(x)

  # Prefer exact mouse-symbol matching. For unmatched symbols only, allow a
  # unique case-insensitive fallback while preserving the requested label.
  index <- match(requested_genes, available_genes)
  match_type <- ifelse(is.na(index), "missing", "exact")

  for (i in which(is.na(index))) {
    hits <- which(tolower(available_genes) == tolower(requested_genes[i]))
    if (length(hits) == 1L) {
      index[i] <- hits
      match_type[i] <- "case-insensitive"
    } else if (length(hits) > 1L) {
      match_type[i] <- "ambiguous"
    }
  }

  audit <- data.frame(
    module = module_name,
    requested_symbol = requested_genes,
    matched_symbol = ifelse(is.na(index), NA_character_, available_genes[index]),
    status = match_type,
    stringsAsFactors = FALSE
  )

  missing_genes <- requested_genes[match_type == "missing"]
  ambiguous_genes <- requested_genes[match_type == "ambiguous"]
  case_fixed <- requested_genes[match_type == "case-insensitive"]

  if (length(case_fixed) > 0L) {
    message("[", module_name, "] case-insensitive matches: ", paste(case_fixed, collapse = ", "))
  }
  if (length(missing_genes) > 0L) {
    warning(
      "[", module_name, "] absent from exp and skipped: ",
      paste(missing_genes, collapse = ", "),
      call. = FALSE
    )
  }
  if (length(ambiguous_genes) > 0L) {
    warning(
      "[", module_name, "] ambiguous case-insensitive matches and skipped: ",
      paste(ambiguous_genes, collapse = ", "),
      call. = FALSE
    )
  }

  keep <- !is.na(index)
  if (!any(keep)) {
    stop("[", module_name, "] none of the requested genes were found in exp.")
  }

  module_mat <- x[index[keep], , drop = FALSE]
  rownames(module_mat) <- requested_genes[keep]

  log_mat <- if (already_log2) module_mat else log2(module_mat + 1)
  row_sd <- apply(log_mat, 1, stats::sd)
  zero_variance <- !is.finite(row_sd) | row_sd == 0

  if (any(zero_variance)) {
    constant_genes <- rownames(log_mat)[zero_variance]
    audit$status[match(audit$requested_symbol, constant_genes, nomatch = 0L) > 0L] <- "zero-variance"
    warning(
      "[", module_name, "] zero-variance genes skipped: ",
      paste(constant_genes, collapse = ", "),
      call. = FALSE
    )
    log_mat <- log_mat[!zero_variance, , drop = FALSE]
  }

  if (nrow(log_mat) == 0L) {
    stop("[", module_name, "] no variable genes remained after filtering.")
  }

  # Equivalent to the original t(scale(t(...))) logic, now after log2(x+1).
  z_mat <- t(scale(t(log_mat), center = TRUE, scale = TRUE))
  z_mat[z_mat >  z_limit] <-  z_limit
  z_mat[z_mat < -z_limit] <- -z_limit

  list(mat = z_mat, audit = audit)
}

module_results <- setNames(
  lapply(
    names(module_genes),
    function(nm) prepare_module(nm, module_genes[[nm]], exp_mat)
  ),
  names(module_genes)
)

module_mats <- lapply(module_results, `[[`, "mat")
gene_audit <- do.call(rbind, lapply(module_results, `[[`, "audit"))
rownames(gene_audit) <- NULL
utils::write.csv(
  gene_audit,
  file = file.path(out_dir, "module_gene_audit.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# 4. Shared colours and annotation

sample_group <- factor(
  ifelse(grepl("^NC", sample_order), "NC", "CIITA OE"),
  levels = c("NC", "CIITA OE")
)

annotation_df <- data.frame(Group = sample_group, row.names = sample_order)

group_annotation <- ComplexHeatmap::HeatmapAnnotation(
  df = annotation_df,
  col = list(
    Group = c("NC" = "#1F77B4", "CIITA OE" = "#D62728")
  ),
  show_annotation_name = FALSE,
  simple_anno_size = grid::unit(3, "mm"),
  annotation_legend_param = list(
    Group = list(
      title = "Group",
      at = c("NC", "CIITA OE"),
      labels = c("NC", "CIITA OE"),
      nrow = 1,
      direction = "horizontal"
    )
  )
)

z_col_fun <- circlize::colorRamp2(
  c(-z_limit, 0, z_limit),
  c("#2673A3", "#FFFFFF", "#AA361D")
)

make_module_heatmap <- function(module_name, mat) {
  ComplexHeatmap::Heatmap(
    mat,
    name = "Row Z-score",
    col = z_col_fun,
    na_col = "#D9D9D9",
    top_annotation = group_annotation,
    column_split = sample_group,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    cluster_column_slices = FALSE,
    column_gap = grid::unit(2, "mm"),
    column_title = module_name,
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    column_names_gp = grid::gpar(fontsize = 8),
    column_names_rot = 45,
    row_names_gp = grid::gpar(fontsize = 8, fontface = "italic"),
    rect_gp = grid::gpar(col = "#F2F2F2", lwd = 0.5),
    border = TRUE,
    use_raster = FALSE,
    heatmap_legend_param = list(
      title = "Row Z-score",
      at = c(-z_limit, 0, z_limit),
      labels = c(paste0("-", z_limit), "0", as.character(z_limit)),
      direction = "horizontal",
      title_position = "topcenter",
      legend_width = grid::unit(30, "mm")
    )
  )
}

save_heatmap_pdf <- function(ht, file, width, height, ...) {
  grDevices::pdf(
    file,
    width = width,
    height = height,
    useDingbats = FALSE
  )
  on.exit(grDevices::dev.off(), add = TRUE)

  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE,
    ...
  )

  invisible(file)
}

# 5. Save three separate module heatmaps

module_heatmaps <- setNames(vector("list", length(module_mats)), names(module_mats))

for (nm in names(module_mats)) {
  ht <- make_module_heatmap(nm, module_mats[[nm]])
  module_heatmaps[[nm]] <- ht

  pdf_height <- max(3.5, 1.7 + 0.24 * nrow(module_mats[[nm]]))
  save_heatmap_pdf(
    ht = ht,
    file = file.path(out_dir, paste0(file_stem[[nm]], "_heatmap.pdf")),
    width = 4.6,
    height = pdf_height
  )
}

# 6. Save a horizontal combined panel: samples in rows, genes in columns

group_row_annotation <- ComplexHeatmap::rowAnnotation(
  df = annotation_df,
  col = list(
    Group = c("NC" = "#1F77B4", "CIITA OE" = "#D62728")
  ),
  show_annotation_name = FALSE,
  simple_anno_size = grid::unit(3, "mm"),
  annotation_legend_param = list(
    Group = list(
      title = "Group",
      at = c("NC", "CIITA OE"),
      labels = c("NC", "CIITA OE"),
      nrow = 1,
      direction = "horizontal"
    )
  )
)

make_horizontal_module_heatmap <- function(module_name, mat, module_index) {
  display_mat <- t(mat)  # rows = samples; columns = genes
  is_first <- module_index == 1L

  ComplexHeatmap::Heatmap(
    display_mat,
    name = paste0("module_z_", module_index),
    col = z_col_fun,
    na_col = "#D9D9D9",
    left_annotation = if (is_first) group_row_annotation else NULL,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = is_first,
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 8),
    column_title = module_name,
    column_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
    column_names_gp = grid::gpar(fontsize = 8, fontface = "italic"),
    column_names_rot = 45,
    rect_gp = grid::gpar(col = "#F2F2F2", lwd = 0.5),
    border = TRUE,
    width = grid::unit(5 * ncol(display_mat), "mm"),
    height = grid::unit(5 * nrow(display_mat), "mm"),
    use_raster = FALSE,
    show_heatmap_legend = is_first,
    heatmap_legend_param = list(
      title = "Gene Z-score",
      at = c(-z_limit, 0, z_limit),
      labels = c(paste0("-", z_limit), "0", as.character(z_limit)),
      direction = "horizontal",
      title_position = "topcenter",
      legend_width = grid::unit(30, "mm")
    )
  )
}

horizontal_heatmaps <- Map(
  function(nm, i) make_horizontal_module_heatmap(nm, module_mats[[nm]], i),
  names(module_mats),
  seq_along(module_mats)
)

ht_combined <- Reduce(`+`, horizontal_heatmaps)

save_heatmap_pdf(
  ht = ht_combined,
  file = file.path(out_dir, "three_modules_horizontal_heatmap.pdf"),
  width = 9.5,
  height = 4.5,
  ht_gap = grid::unit(4, "mm")
)

message("Heatmaps saved to: ", normalizePath(out_dir, winslash = "/", mustWork = FALSE))

# Optional interactive preview in RStudio:

#   ht_combined,
