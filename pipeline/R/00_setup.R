# =============================================================================
# Packages, shared helpers, colour palettes and factor orders.
# Package load order mirrors the original working scripts (ggtern first),
# because ggtern modifies ggplot2 internals when attached.
# =============================================================================

suppressPackageStartupMessages({
  library(ggtern)
  library(dplyr)
  library(readr)
  library(RColorBrewer)
  library(tidyverse)
  library(caret)
  library(randomForest)
  library(viridis)
  library(ggpubr)
  library(patchwork)
  library(cowplot)
  library(ape)
  library(stringr)
  library(vegan)
  library(phyloseq)
  library(picante)
  library(rstatix)
  library(lme4)
  library(lmerTest)
  library(MuMIn)
  library(car)
  library(betareg)
  library(lmtest)
  library(pairwiseAdonis)
  library(broom)
  library(tibble)
  library(ggh4x)
  library(grid)
  library(gridExtra)
  library(fastshap)
  library(shapviz)
})

# Same explicit aliases the working script set (avoid masking by car/MASS/etc.)
select  <- dplyr::select
filter  <- dplyr::filter
mutate  <- dplyr::mutate
arrange <- dplyr::arrange

# ---- small helpers ----------------------------------------------------------

dir_create <- function(...) {
  p <- file.path(...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

# Rscript's default device is pdf(), which cannot use system fonts such as
# "Arial" (used for the diet emoji in the PCoA plots) and errors when grobs are
# drawn off-screen (ggarrange, get_legend). Use a ragg (system-font aware)
# scratch device instead, and ragg / cairo devices for saved files.
options(device = function(...) ragg::agg_png(tempfile(fileext = ".png"), width = 2000, height = 2000, res = 150))

device_for <- function(ext) {
  switch(ext, jpg = ragg::agg_jpeg, jpeg = ragg::agg_jpeg, png = ragg::agg_png,
         tiff = ragg::agg_tiff, pdf = grDevices::cairo_pdf, NULL)
}

#' Save a ggplot / grob in all configured formats.
save_plot <- function(plot, name, dir, width, height, cfg, units = "in",
                      dpi = 300, bg = NULL, formats = cfg$fig_formats, ...) {
  dir_create(dir)
  for (ext in formats) {
    args <- list(filename = file.path(dir, paste0(name, ".", ext)), plot = plot,
                 width = width, height = height, units = units, dpi = dpi,
                 device = device_for(ext), ...)
    if (!is.null(bg)) args$bg <- bg
    if (ext == "tiff" && !is.null(cfg$tiff_compression)) args$compression <- cfg$tiff_compression
    do.call(ggplot2::ggsave, args)
  }
  invisible(file.path(dir, paste0(name, ".", formats)))
}

#' Keep plot objects so later steps (figure panels) can reuse them.
stash_plot <- function(cfg, obj, name) {
  d <- dir_create(cfg$out_dir, "intermediate", "plots")
  saveRDS(obj, file.path(d, paste0(name, ".rds")))
}
load_stashed_plot <- function(cfg, name) {
  f <- file.path(cfg$out_dir, "intermediate", "plots", paste0(name, ".rds"))
  if (!file.exists(f)) stop("Plot '", name, "' not found; run the step that creates it first: ", f)
  readRDS(f)
}

extract_genus <- function(t) {
  if (!grepl("g__", t)) return(NA_character_)
  g <- sub(".*g__([^;]+).*", "\\1", t)
  if (g == "" || is.na(g)) return(NA_character_) else return(g)
}

clr_transform <- function(x) {
  x <- x + 1                      # pseudocount 1
  log(x / exp(mean(log(x))))
}

#' Rarefied (optional) genus-level CLR matrix from a df with d__Bacteria columns.
genus_clr <- function(df, rarefy_depth = NULL, seed = NULL) {
  ab <- df[, grep("d__Bacteria", colnames(df)), drop = FALSE]
  if (!is.null(rarefy_depth)) {
    if (!is.null(seed)) set.seed(seed)
    ab <- rrarefy(ab, sample = rarefy_depth)
  }
  gn <- sapply(colnames(ab), extract_genus)
  keep <- !is.na(gn)
  g <- t(rowsum(t(ab[, keep, drop = FALSE]), group = gn[keep], na.rm = TRUE))
  g <- g[, !(colnames(g) %in% c("Chloroplast", "Mitochondria")), drop = FALSE]
  t(apply(g, 1, clr_transform))
}

sig_stars <- function(p) dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**",
                                          p < 0.05 ~ "*", TRUE ~ "ns")

# ---- factor orders ------------------------------------------------------------

family_diet_levels <- c(
  # Arthropod specialists
  "Vespertilionidae_Arthropod", "Molossidae_Arthropod", "Hipposideridae_Arthropod",
  "Miniopteridae_Arthropod", "Mormoopidae_Arthropod", "Rhinolophidae_Arthropod",
  "Phyllostomidae_Arthropod", "Vespertilionidae_Arthropod_Fish",
  # Frugivores/Nectarivores
  "Phyllostomidae_Fruit_Arthropod", "Phyllostomidae_Flower_Arthropod",
  "Phyllostomidae_Fruit_Flower", "Pteropodidae_Fruit_Flower",
  "Phyllostomidae_Fruit_Foliage", "Pteropodidae_Fruit_Foliage",
  "Phyllostomidae_Flower", "Pteropodidae_Flower",
  # Piscivores/Mixed aquatic
  "Noctilionidae_Fish_Arthropod", "Noctilionidae_Fish_Crustacean",
  "Vespertilionidae_Fish_Arthropod", "Vespertilionidae_Fish_Crustacean",
  "Molossidae_Arthropod_Fish", "Mormoopidae_Fish", "Vespertilionidae_Fish",
  # Sanguivores
  "Phyllostomidae_Blood"
)

cw_familydiet_levels <- c(
  paste0("Wild_", family_diet_levels),
  paste0("Captive_", setdiff(family_diet_levels,
                             c("Vespertilionidae_Arthropod_Fish", "Noctilionidae_Fish_Arthropod",
                               "Noctilionidae_Fish_Crustacean", "Vespertilionidae_Fish_Arthropod",
                               "Vespertilionidae_Fish_Crustacean", "Molossidae_Arthropod_Fish",
                               "Mormoopidae_Fish", "Vespertilionidae_Fish")))
)

# ---- palettes ---------------------------------------------------------------------

diet_colors <- c(
  "Arthropod" = "#ff5e2b", "Arthropod_Fish" = "#ff992b", "Blood" = "#ba0970",
  "Fish" = "#303F9F", "Fish_Arthropod" = "#05abe3", "Fish_Crustacean" = "#8be4f0",
  "Flower" = "#f2be11", "Flower_Arthropod" = "#e3dc05", "Fruit" = "#1ab029",
  "Fruit_Arthropod" = "#25613f", "Fruit_Flower" = "#b6d91a", "Fruit_Foliage" = "#2E8B57"
)

diet_shapes <- c(
  "Arthropod" = 18, "Arthropod_Fish" = 9, "Blood" = 16, "Fish" = 17,
  "Fish_Arthropod" = 14, "Fish_Crustacean" = 14, "Flower" = 8, "Flower_Arthropod" = 8,
  "Fruit" = 15, "Fruit_Arthropod" = 16, "Fruit_Flower" = 16, "Fruit_Foliage" = 16
)

bat_family_colors <- c(
  "Phyllostomidae" = "#1ab029", "Pteropodidae" = "#b6d91a", "Vespertilionidae" = "#ff5e2b",
  "Molossidae" = "#ff992b", "Hipposideridae" = "#ba0970", "Miniopteridae" = "#303F9F",
  "Mormoopidae" = "#05abe3", "Noctilionidae" = "#8be4f0", "Rhinolophidae" = "#e3dc05"
)

family_diet_colors <- c(
  "Vespertilionidae_Arthropod" = "#ff6f3c", "Molossidae_Arthropod" = "#ff922b",
  "Hipposideridae_Arthropod" = "#d95d39", "Miniopteridae_Arthropod" = "#c44536",
  "Mormoopidae_Arthropod" = "#ff8c42", "Rhinolophidae_Arthropod" = "#ffa552",
  "Phyllostomidae_Arthropod" = "#e66532", "Vespertilionidae_Arthropod_Fish" = "#d4947f",
  "Molossidae_Arthropod_Fish" = "#825344",
  "Phyllostomidae_Fruit_Arthropod" = "#caf035", "Phyllostomidae_Flower_Arthropod" = "#a1d907",
  "Phyllostomidae_Fruit_Flower" = "#2da61f", "Pteropodidae_Fruit_Flower" = "#80db6e",
  "Phyllostomidae_Fruit_Foliage" = "#3c8f46", "Pteropodidae_Fruit_Foliage" = "#0a6e01",
  "Pteropodidae_Flower" = "#1ae8c6", "Phyllostomidae_Flower" = "#04c4c7",
  "Vespertilionidae_Fish_Arthropod" = "#0ac0fc", "Noctilionidae_Fish_Arthropod" = "#0280bf",
  "Vespertilionidae_Fish_Crustacean" = "#0953e6", "Vespertilionidae_Fish" = "#1133cf",
  "Mormoopidae_Fish" = "#0e1a8f",
  "Phyllostomidae_Blood" = "#cc0000"
)

cw_familydiet_colors <- c(
  "Captive_Phyllostomidae_Fruit_Arthropod" = "#e36740",
  "Wild_Phyllostomidae_Fruit_Arthropod"    = "#2d7a47",
  "Captive_Vespertilionidae_Arthropod"     = "#e36740",
  "Wild_Vespertilionidae_Arthropod"        = "#2d7a47"
)
cw_familydiet_shapes <- c(
  "Captive_Phyllostomidae_Fruit_Arthropod" = 18, "Wild_Phyllostomidae_Fruit_Arthropod" = 18,
  "Captive_Vespertilionidae_Arthropod" = 9, "Wild_Vespertilionidae_Arthropod" = 9
)

diet_images <- c(
  "Arthropod" = "\U0001FAB2", "Arthropod_Fish" = "\U0001FAB2", "Blood" = "\U0001FA78",
  "Fish" = "\U0001F41F", "Fish_Arthropod" = "\U0001F41F", "Fish_Crustacean" = "\U0001F41F",
  "Flower" = "\U0001F338", "Flower_Arthropod" = "\U0001F338",
  "Fruit" = "\U0001F34E", "Fruit_Arthropod" = "\U0001F34E", "Fruit_Flower" = "\U0001F34E",
  "Fruit_Foliage" = "\U0001F34E"
)

custom_genus_colors <- c(
  "Actinobacillus" = "#F5BB1D", "Escherichia-Shigella" = "#D62728", "Helicobacter" = "#11289C",
  "Cetobacterium" = "#E377C2", "Bacillus" = "#BCBD22", "Lactococcus" = "#49F2CE",
  "Mycoplasma" = "#FF1493", "Enterococcus" = "#17BECF",
  "Burkholderia-Caballeronia-Paraburkholderia" = "#2CA02C",
  "Clostridium_sensu_stricto_1" = "#FF7F0E", "Candidatus_Arthromitus" = "#8C564B",
  "Ureaplasma" = "#3182BD", "Proteus" = "#FF9896", "Streptococcus" = "#6A3D9A",
  "Corynebacterium" = "#B10026", "Morganella" = "#FDAE61", "Staphylococcus" = "#8B008B",
  "Photobacterium" = "#0B64BF", "Paraclostridium" = "#543005", "Orbus" = "#A6D96A",
  "Edwardsiella" = "#8B0000", "Hafnia-Obesumbacterium" = "#1B9E77", "Bacteroides" = "#00BFC4",
  "Serratia" = "#FDB462", "Romboutsia" = "#AFAAF0"
)
