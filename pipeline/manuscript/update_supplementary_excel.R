#!/usr/bin/env Rscript
# =============================================================================
# Update the numbers in the supplementary Excel tables (Tables S19-S36) from
# the pipeline outputs, in place (layout and formatting kept). Rows are matched
# by their key columns; anything unmatched is reported, never guessed.
#   Rscript manuscript/update_supplementary_excel.R <in.xlsx> <out.xlsx>
# Writes a change log next to <out.xlsx>.
# =============================================================================
suppressPackageStartupMessages({ library(openxlsx); library(readxl) })
a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
root <- normalizePath(file.path(dirname(f), ".."), winslash = "/")
args <- commandArgs(TRUE); infile <- args[1]; outfile <- args[2]
rd <- function(ds, x) read.csv(file.path(root, "output", ds, x), check.names = FALSE, stringsAsFactors = FALSE)

# sheet -> source csv, key columns (sheet header names), value columns, csv names for keys
specs <- list(
  list(tab = "S19", csv = "statistics/alpha_dietgroup_kruskal_results.csv", keys = c(Metric = ".y."), vals = c("n", "statistic", "df", "p")),
  list(tab = "S20", csv = "statistics/alpha_dietgroup_dunn_test.csv", keys = c(Metric = "metric", group1 = "group1", group2 = "group2"),
       vals = c("n1", "n2", "statistic", "p", "p.adj", "p.adj.signif")),
  list(tab = "S21", csv = "statistics/alpha_cw_familydiet_kruskal_results.csv", keys = c(Metric = ".y."), vals = c("n", "statistic", "df", "p")),
  list(tab = "S22", csv = "statistics/alpha_cw_familydiet_dunn_test.csv", keys = c(Metric = "metric", group1 = "group1", group2 = "group2"),
       vals = c("n1", "n2", "statistic", "p", "p.adj", "p.adj.signif")),
  list(tab = "S23", csv = "statistics/beta_dietgroup_permanova_global.csv", keys = c(Term = "term", Metric = "metric"),
       vals = c("df", "SumOfSqs", "R2", "statistic", "p.value")),
  list(tab = "S24", csv = "statistics/beta_dietgroup_permadisp.csv", keys = c(term = "term", metric = "metric"),
       vals = c("df", "sumsq", "meansq", "statistic", "p.value")),
  list(tab = "S25.1", csv = "statistics/beta_familydiet_pairwise_summary.csv", ds = "160",
       keys = c(Metric = "Metric", Test_Type = "Test_Type", Comparison = "Comparison"), vals = c("F_Model", "R2", "P_Value")),
  list(tab = "S25.2", csv = "statistics/beta_familydiet_pairwise_summary.csv", ds = "250",
       keys = c(Metric = "Metric", Test_Type = "Test_Type", Comparison = "Comparison"), vals = c("F_Model", "R2", "P_Value")),
  list(tab = "S26", csv = "statistics/beta_cw_familydiet_permanova_global.csv", keys = c(Term = "term", Metric = "metric"),
       vals = c("df", "SumOfSqs", "R2", "statistic", "p.value")),
  list(tab = "S27", csv = "statistics/beta_cw_familydiet_permadisp.csv", keys = c(Term = "term", Metric = "metric"),
       vals = c("df", "sumsq", "meansq", "statistic", "p.value")),
  list(tab = "S28", csv = "statistics/beta_cw_familydiet_pairwise_summary.csv",
       keys = c(Metric = "Metric", Test_Type = "Test_Type", Comparison = "Comparison"), vals = c("F_Model", "R2", "P_Value")),
  list(tab = "S29.1", csv = "Average_Rel_Abundance_Families.csv", ds = "160",
       keys = c(Family_Diet = "Family_Diet", Bacterial_Family = "Bacterial_Family"), vals = c("Average_Relative_Abundance")),
  list(tab = "S29.2", csv = "Average_Rel_Abundance_Families.csv", ds = "250",
       keys = c(Family_Diet = "Family_Diet", Bacterial_Family = "Bacterial_Family"), vals = c("Average_Relative_Abundance")),
  list(tab = "S30.1", csv = "Average_Rel_Abundance_Genera.csv", ds = "160",
       keys = c(Family_Diet = "Family_Diet", Taxon = "Taxon"), vals = c("Average_Relative_Abundance")),
  list(tab = "S30.2", csv = "Average_Rel_Abundance_Genera.csv", ds = "250",
       keys = c(Family_Diet = "Family_Diet", Taxon = "Taxon"), vals = c("Average_Relative_Abundance")),
  list(tab = "S31", csv = "statistics/rf_model_performance_familydiet_multi.csv", ds = "160", keys = c(mtry = "mtry"),
       vals = c("Accuracy", "Kappa", "AccuracySD", "KappaSD", "Best_Model"), block = 1),
  list(tab = "S32", csv = "statistics/rf_model_performance_familydiet_multi.csv", ds = "250", keys = c(mtry = "mtry"),
       vals = c("Accuracy", "Kappa", "AccuracySD", "KappaSD", "Best_Model"), block = 2)
)
# misclassified tables: whole-table comparison only (keys are row numbers)
whole <- list(S33 = c("160", "statistics/misclassified_samples_familydiet_multidiet.csv"),
              S34 = c("250", "statistics/misclassified_samples_familydiet_multidiet.csv"),
              S35 = c("160", "statistics/misclassified_samples_cwfamilydiet_multidiet.csv"),
              S36 = c("250", "statistics/misclassified_samples_cwfamilydiet_multidiet.csv"))

wb <- loadWorkbook(infile)
sheets <- names(wb)
log <- data.frame()
addlog <- function(...) log <<- dplyr::bind_rows(log, data.frame(..., stringsAsFactors = FALSE))
num_or_chr <- function(v) { n <- suppressWarnings(as.numeric(v)); if (!is.na(n)) n else v }
same <- function(old, new) {
  isna <- function(v) is.na(v) || v %in% c("", "NA")
  if (isna(old) && isna(new)) return(TRUE)
  on <- suppressWarnings(as.numeric(old)); nn <- suppressWarnings(as.numeric(new))
  if (!is.na(on) && !is.na(nn)) return(abs(on - nn) <= 1e-9 * max(1, abs(on)))
  identical(as.character(old), as.character(new))
}

grid_of <- function(sh) as.matrix(read_excel(infile, sheet = sh, col_names = FALSE, col_types = "text",
                                             range = "A1:AZ3000", .name_repair = "minimal"))

for (sp in specs) {
  sh <- sheets[grepl(paste0("(_| )", gsub(".", "\\.", sp$tab, fixed = TRUE), "($|[^0-9.])"), sheets)]
  if (!length(sh)) { addlog(table = sp$tab, status = "sheet not found"); next }
  sh <- sh[1]; g <- grid_of(sh); g[is.na(g)] <- ""
  # header row: the first row holding all key names
  hdr <- which(apply(g, 1, function(r) all(names(sp$keys) %in% r)))[1]
  if (is.na(hdr)) { addlog(table = sp$tab, status = "header row not found"); next }
  keycols <- match(names(sp$keys), g[hdr, ])
  # dataset blocks: "160 bp"/"250 bp" labels on header row; else single dataset
  lab <- which(grepl("^(160|250) ?bp$", g[hdr, ]))
  if (length(lab)) {
    blocks <- lapply(seq_along(lab), function(i) list(ds = sub(" ?bp", "", g[hdr, lab[i]]),
                                                     from = lab[i], to = if (i < length(lab)) lab[i + 1] - 1 else ncol(g)))
    vrow <- hdr + 1
  } else {
    ds <- if (!is.null(sp$ds)) sp$ds else stop("no dataset for ", sp$tab)
    blocks <- list(list(ds = ds, from = 1, to = ncol(g))); vrow <- hdr
  }
  # S31/S32 share one sheet: restrict rows to the requested table block
  rows_all <- (vrow + 1):nrow(g)
  if (!is.null(sp$block)) {
    caps <- which(apply(g, 1, function(r) any(grepl("^Table S3[12]\\.", r)))); hdrs <- which(apply(g, 1, function(r) "mtry" %in% r))
    hdr_use <- hdrs[sp$block]; vrow <- hdr_use
    end <- if (sp$block == 1) caps[2] - 1 else nrow(g)
    rows_all <- (hdr_use + 1):end
  }
  for (b in blocks) {
    csv <- rd(b$ds, sp$csv)
    vcols <- sapply(sp$vals, function(v) { j <- which(g[vrow, b$from:b$to] == v)[1]; if (is.na(j)) NA else b$from + j - 1 })
    if (any(is.na(vcols))) { addlog(table = sp$tab, dataset = b$ds, status = paste("value columns missing:", paste(sp$vals[is.na(vcols)], collapse = ","))); next }
    n_rows <- 0; n_chg <- 0; unmatched <- 0
    for (r in rows_all) {
      k <- g[r, keycols]; if (all(k == "")) next
      if (any(grepl("^Table S", k))) break
      hit <- which(Reduce(`&`, lapply(seq_along(k), function(i) as.character(csv[[sp$keys[i]]]) == k[i])))
      if (!length(hit) && "Comparison" %in% names(sp$keys)) {   # pairwise label may list the two groups in the other order
        k2 <- k; ci <- which(names(sp$keys) == "Comparison"); pr <- strsplit(k[ci], "_vs_", fixed = TRUE)[[1]]
        if (length(pr) == 2) { k2[ci] <- paste(pr[2], pr[1], sep = "_vs_")
          hit <- which(Reduce(`&`, lapply(seq_along(k2), function(i) as.character(csv[[sp$keys[i]]]) == k2[i]))) }
      }
      if (length(hit) != 1) { unmatched <- unmatched + 1
        addlog(table = sp$tab, dataset = b$ds, status = "row not matched", key = paste(k, collapse = " | ")); next }
      n_rows <- n_rows + 1
      for (i in seq_along(sp$vals)) {
        new <- csv[[sp$vals[i]]][hit]; old <- g[r, vcols[i]]; if (old == "") old <- NA
        if (!same(old, new)) {
          n_chg <- n_chg + 1
          addlog(table = sp$tab, dataset = b$ds, status = "changed", key = paste(k, collapse = " | "),
                 column = sp$vals[i], old = as.character(old), new = as.character(new))
          writeData(wb, sh, num_or_chr(new), startCol = vcols[i], startRow = r, colNames = FALSE)
        }
      }
    }
    extra <- nrow(csv) - n_rows
    addlog(table = sp$tab, dataset = b$ds, status = sprintf("summary: %d rows matched, %d cells changed, %d sheet rows unmatched, %d csv rows not in sheet",
                                                          n_rows, n_chg, unmatched, max(0, extra)))
  }
}

for (tb in names(whole)) {
  sh <- sheets[grepl(paste0("S", substring(tb, 2), "$"), sheets)]
  if (!length(sh)) next
  g <- grid_of(sh); g[is.na(g)] <- ""
  csv <- rd(whole[[tb]][1], whole[[tb]][2])
  hdr <- which(apply(g, 1, function(r) all(names(csv)[1:3] %in% r)))[1]
  cols <- match(names(csv), g[hdr, ])
  body <- g[(hdr + 1):(hdr + nrow(csv)), cols, drop = FALSE]
  n_diff <- sum(mapply(function(o, n) !same(o, n), body, as.matrix(csv)))
  nrow_sheet <- sum(g[(hdr + 1):nrow(g), cols[1]] != "")
  addlog(table = tb, dataset = whole[[tb]][1],
         status = sprintf("whole-table check: sheet rows %d, csv rows %d, differing cells %d%s", nrow_sheet, nrow(csv), n_diff,
                          if (n_diff > 0 || nrow_sheet != nrow(csv)) " -> REPLACED" else " (unchanged)"))
  if (n_diff > 0 || nrow_sheet != nrow(csv)) {
    if (nrow_sheet > nrow(csv)) deleteData(wb, sh, cols = cols, rows = (hdr + 1):(hdr + nrow_sheet), gridExpand = TRUE)
    writeData(wb, sh, csv, startCol = min(cols), startRow = hdr + 1, colNames = FALSE)
  }
}

saveWorkbook(wb, outfile, overwrite = TRUE)
logf <- sub("\\.xlsx$", "_update_log.csv", outfile)
write.csv(log, logf, row.names = FALSE)
print(log[grepl("summary|check|not|missing", log$status), intersect(c("table", "dataset", "status", "key"), names(log))], row.names = FALSE)
cat("Changed cells:", sum(log$status == "changed"), "| log:", logf, "\n")
