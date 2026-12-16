# Start from the repository root. The selected module owns its working directory.
run_analysis <- function(script) {
  repo <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  available <- list.files(pattern = "^[0-9]{2}_", full.names = FALSE)
  scripts <- unlist(lapply(available, function(folder) {
    file.path(folder, list.files(folder, pattern = "[.]R$", recursive = TRUE))
  }))
  if (!script %in% scripts) stop("Choose a repository-relative R script from docs/scripts.md")
  root <- Sys.getenv("CIITA_WORK", unset = file.path(repo, "work"))
  if (!nzchar(root)) stop("CIITA_WORK must be a nonempty directory path.")
  module <- file.path(root, strsplit(script, "/", fixed = TRUE)[[1]][1])
  dir.create(module, recursive = TRUE, showWarnings = FALSE)
  module <- normalizePath(module, winslash = "/", mustWork = TRUE)
  previous <- setwd(module)
  on.exit(setwd(previous), add = TRUE)
  Sys.setenv(CIITA_MODULE = module, CIITA_REPO = repo)
  message("Working directory: ", module)
  source(file.path(repo, script), local = .GlobalEnv, encoding = "UTF-8", print.eval = TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript --vanilla run.R MODULE/SCRIPT.R")
  run_analysis(args[[1]])
}
