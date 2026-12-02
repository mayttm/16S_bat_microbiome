# =============================================================================
# Figure 5 (redesign, 2026-12-01; called at the end of STEP pathogen)
# Dot matrix by phylogeny-diet group: dot size = % of screened samples in the
# group with >= 1 read of the taxon; fill = mean relative abundance; right bar =
# % of all screened samples positive. Denominator = all samples with a BLAST
# file in the group (Julia's prevalence tables used only samples with >= 1
# pathogen read). Groups with n < 5 omitted. Panel B shows species positive in
# >= cfg$pathogen_fig_min_prev of screened samples.
# =============================================================================

pathogen_guild <- function(fd) factor(dplyr::case_when(
  grepl("Blood", fd) ~ "Sanguinivore", grepl("Fish", fd) ~ "Piscivore",
  grepl("Fruit|Flower", fd) ~ "Frugivore /\nnectarivore", TRUE ~ "Insectivore"),
  levels = c("Insectivore", "Frugivore /\nnectarivore", "Piscivore", "Sanguinivore"))

pathogen_dotplot <- function(cfg, level, meta, n_grp, fd_levels, min_prev = 0) {
  d <- file.path(cfg$out_dir, "_PATHOGEN", if (level == "genus") "Genus" else "Species")
  cc <- read.csv(file.path(d, paste0("pathogen_", level, "_counts_per_sample.csv")), stringsAsFactors = FALSE)
  cc$taxon <- cc[[if (level == "genus") "Genus" else "binomial"]]
  cc <- merge(cc, meta[, c("sampleid", "Family_Diet")], by.x = "sample", by.y = "sampleid")
  summ <- cc %>% group_by(Family_Diet, taxon) %>%
    summarise(n_pos = n_distinct(sample[reads > 0]), sum_ra = sum(rel_abund, na.rm = TRUE), .groups = "drop") %>%
    mutate(n = as.numeric(n_grp[Family_Diet]), prev = n_pos / n, mean_ra = sum_ra / n)
  overall <- cc %>% group_by(taxon) %>% summarise(prev_all = n_distinct(sample[reads > 0]) / nrow(meta), .groups = "drop")
  keep <- overall %>% filter(prev_all >= min_prev) %>% arrange(prev_all) %>% pull(taxon)
  write.csv(summ %>% filter(Family_Diet %in% fd_levels) %>% arrange(taxon, Family_Diet) %>%
              mutate(prevalence_pct = 100 * prev, mean_rel_abund_pct = 100 * mean_ra) %>%
              select(taxon, Family_Diet, n, n_pos, prevalence_pct, mean_rel_abund_pct),
            file.path(d, paste0("fig5_", level, "_prevalence_by_family_diet.csv")), row.names = FALSE)
  pd <- summ %>% filter(taxon %in% keep, Family_Diet %in% fd_levels) %>%
    mutate(taxon = factor(taxon, levels = keep), Family_Diet = factor(Family_Diet, levels = fd_levels),
           guild = pathogen_guild(as.character(Family_Diet)))
  ncol_guild <- as.numeric(table(pathogen_guild(fd_levels)))
  lab_fd <- function(x) paste0(sub("_", "\n", sub("_Arthropod_Fish$", "_Arthropod+Fish", x)), "\n(n=", n_grp[x], ")")
  p <- ggplot(pd, aes(Family_Diet, taxon)) +
    geom_point(aes(size = prev * 100, fill = mean_ra * 100), shape = 21, colour = "grey30", stroke = 0.2) +
    scale_size_area(name = "Samples positive (%)", max_size = 6, breaks = c(10, 25, 50, 75), limits = c(0, 100)) +
    scale_fill_viridis_c(name = "Mean relative\nabundance (%)", option = "C", trans = "sqrt", direction = -1) +
    scale_x_discrete(labels = lab_fd) +
    facet_grid(. ~ guild, scales = "free_x", space = "free_x") +
    # the one-group Sanguinivore panel gets extra width so its header fits
    ggh4x::force_panelsizes(cols = pmax(ncol_guild, 2.2)) +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
          axis.text.y = element_text(face = "italic", size = 9),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(face = "bold", size = 10),
          panel.grid.major = element_line(colour = "grey92"))
  bar <- ggplot(overall %>% filter(taxon %in% keep) %>% mutate(taxon = factor(taxon, levels = keep)),
                aes(prev_all * 100, taxon)) + geom_col(fill = "grey55", width = 0.7) +
    labs(x = "All samples\npositive (%)", y = NULL) + theme_bw(base_size = 10) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid.major.y = element_blank())
  p + bar + plot_layout(widths = c(6, 1), guides = "collect")
}

pathogen_figure <- function(cfg) {
  meta <- read.csv(cfg$pathogen$metadata, stringsAsFactors = FALSE)
  screened <- sub("_deblur$", "", tools::file_path_sans_ext(list.files(cfg$pathogen$blast_dir, pattern = "\\.csv$")))
  meta <- meta[meta$sampleid %in% screened, ]
  meta$Family_Diet <- paste(meta$bat_family, meta$Diet_type, sep = "_")
  n_grp <- table(meta$Family_Diet)
  fd_levels <- intersect(family_diet_levels, names(n_grp)[n_grp >= 5])
  pa <- pathogen_dotplot(cfg, "genus", meta, n_grp, fd_levels)
  pb <- pathogen_dotplot(cfg, "species", meta, n_grp, fd_levels, min_prev = cfg$pathogen_fig_min_prev)
  fig <- (pa / pb) + plot_layout(heights = c(1, 0.8)) + plot_annotation(tag_levels = list(c("A", "", "B", "")))
  save_plot(fig, paste0("fig5_pathogen_dotplot_", cfg$dataset), dir_create(cfg$out_dir, "_FIGURES"), 13, 15, cfg, bg = "white")
  invisible(fig)
}
