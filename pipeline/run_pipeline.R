#!/usr/bin/env Rscript
# =============================================================================
# Bat microbiome 16S downstream pipeline (160 bp and 250 bp)
#
# Usage (from any folder):
#   Rscript run_pipeline.R                                  # both datasets, all steps
#   Rscript run_pipeline.R --dataset 160                    # one dataset
#   Rscript run_pipeline.R --dataset 250 --steps alpha,beta # selected steps
#
# Steps (in order): prepare alpha beta lmm nesting relabund rf lobocv shap pathogen figures
#   'prepare' must run once before the others; later steps reload its output.
#   'figures' needs alpha, beta, relabund and rf to have run.
#   'lmm' only runs when the dataset config has run_lmm = TRUE (160).
# Each run writes logs/<dataset>_<steps>_<timestamp>.log and sessionInfo.
# =============================================================================

ALL_STEPS <- c("prepare", "alpha", "beta", "lmm", "nesting", "relabund", "rf", "lobocv", "shap", "pathogen", "figures")

get_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) return(normalizePath(dirname(f), winslash = "/"))
  normalizePath(getwd(), winslash = "/")
}
root <- get_root()

parse_args <- function(args) {
  out <- list(dataset = c("160", "250"), steps = ALL_STEPS)
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i]); val <- args[i + 1]
    if (key %in% c("dataset", "steps")) out[[key]] <- strsplit(val, ",")[[1]]
    if (key == "shap_nsim") out$shap_nsim <- as.integer(val)   # quick test runs, e.g. --shap_nsim 2
    i <- i + 2
  }
  if (identical(out$steps, "all")) out$steps <- ALL_STEPS
  bad <- setdiff(out$steps, ALL_STEPS)
  if (length(bad)) stop("Unknown step(s): ", paste(bad, collapse = ", "))
  out$steps <- ALL_STEPS[ALL_STEPS %in% out$steps]
  out
}
opt <- parse_args(commandArgs(TRUE))

for (f in c("config/config_common.R", "config/config_160.R", "config/config_250.R",
            list.files(file.path(root, "R"), pattern = "\\.R$", full.names = FALSE) |> (\(x) file.path("R", x))())) {
  source(file.path(root, f), encoding = "UTF-8")
}

run_dataset <- function(ds, steps) {
  cfg <- switch(ds, "160" = config_160(root), "250" = config_250(root), stop("Unknown dataset ", ds))
  if (!is.null(opt$shap_nsim)) cfg$shap_nsim <- opt$shap_nsim
  dir_create(cfg$out_dir)
  log_dir <- dir_create(root, "logs")
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_file <- file.path(log_dir, sprintf("%s_%s_%s.log", ds, paste(steps, collapse = "-"), stamp))
  con <- file(log_file, open = "wt")
  sink(con, split = TRUE); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)

  cat("Dataset:", ds, "| steps:", paste(steps, collapse = ", "), "| started:", format(Sys.time()), "\n")
  cat("Permutations: covariate =", cfg$permanova_covariate_perms, "| global =", cfg$permanova_global_perms,
      "| SHAP nsim =", cfg$shap_nsim, "\n")
  cat("Inputs:\n"); for (n in names(cfg$input)) cat(sprintf("  %-20s %s (%s)\n", n, cfg$input[[n]],
                                                         if (file.exists(cfg$input[[n]])) "found" else "MISSING"))
  ctx <- NULL
  for (s in steps) {
    t0 <- Sys.time()
    cat("\n", strrep("#", 78), "\n# STEP ", s, " (", ds, ")  ", format(t0), "\n", strrep("#", 78), "\n", sep = "")
    if (s == "prepare") {
      step_prepare(cfg)
    } else {
      if (is.null(ctx) && !s %in% c("figures", "pathogen")) ctx <- load_context(cfg)
      fn <- get(paste0("step_", s))
      fn(cfg, ctx)
    }
    cat("# STEP ", s, " finished in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min\n", sep = "")
  }
  writeLines(capture.output(sessionInfo()), file.path(cfg$out_dir, "sessionInfo.txt"))
  cat("\nDone:", format(Sys.time()), "\n")
}

for (ds in opt$dataset) run_dataset(ds, opt$steps)
