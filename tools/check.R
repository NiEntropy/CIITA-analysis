# Run from the repository root. No study data or analysis libraries are loaded.
stopifnot(file.exists("run.R"), file.exists("README.md"))
scripts <- list.files(pattern = "^[0-9]{2}_", full.names = FALSE)
scripts <- unlist(lapply(scripts, function(x) list.files(x, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)))
stopifnot(length(scripts) == 42L)
for (f in c("run.R", scripts)) {
  invisible(parse(f, encoding = "UTF-8"))
}
cat("Parsed run.R and", length(scripts), "R analysis scripts.\n")
if ("--packages" %in% commandArgs(trailingOnly = TRUE)) {
  inventory <- read.delim("docs/r-packages.tsv", stringsAsFactors = FALSE)
  installed <- rownames(installed.packages())
  for (x in unique(inventory$module)) {
    missing <- setdiff(inventory$package[inventory$module == x], installed)
    cat(x, if (length(missing)) paste("missing", paste(missing, collapse = ", ")) else "all listed packages found", "\n")
  }
}
