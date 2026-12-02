# =============================================================================
# STEP relabund
# Relative abundance (rarefied to 5000) at bacterial family and genus level:
# per-sample stacked bars by Family_Diet, per-bioproject means, >1% summary tables.
# Source : working script 3493-4317 (160) / 2349-3101 (250)
# =============================================================================

relabund_prepare <- function(cfg, ctx, level = c("family", "genus")) {
  level <- match.arg(level)
  data <- ctx$data
  tax_cols <- grep("^d__", names(data), value = TRUE)
  abundance <- data[, tax_cols]
  prefix <- if (level == "family") "^f__" else "^g__"
  taxon_names <- sapply(colnames(abundance), function(col) {
    parts <- trimws(unlist(strsplit(col, ";")))
    p <- parts[grep(prefix, parts)]
    if (length(p) == 0) return("Unclassified")
    nm <- sub(prefix, "", p)
    if (nm == "" || (level == "genus" && nm == "uncultured")) return("Unclassified")
    nm
  })
  ab <- rowsum(t(abundance), group = taxon_names, reorder = FALSE)
  ab <- ab[!rownames(ab) %in% c("Chloroplast", "Mitochondria"), ]
  ab_df <- as.data.frame(t(ab))
  rownames(ab_df) <- data$index
  if ("Unclassified" %in% colnames(ab_df)) ab_df$Unclassified <- NULL

  valid <- rowSums(ab_df) >= cfg$min_reads
  message(level, ": samples >= ", cfg$min_reads, " reads after removing organelles/unclassified: ",
          sum(valid), " (dropped ", sum(!valid), ")")
  ab_df <- ab_df[valid, ]
  meta <- data[valid, ]
  set.seed(cfg$seed)
  ab_df <- as.data.frame(rrarefy(ab_df, sample = cfg$rarefaction_depth))
  rel <- as.data.frame(ab_df / rowSums(ab_df) * 100)
  top <- names(sort(colSums(rel), decreasing = TRUE)[1:20])
  final <- cbind(rel[, top, drop = FALSE], Other = 100 - rowSums(rel[, top, drop = FALSE]),
                 Sample = meta$index,
                 Family_Diet = factor(meta$Family_Diet, levels = family_diet_levels),
                 Species = meta$taxonomic_species, Animal = meta$Common.name_Species,
                 BioProject = meta$bioproject)
  list(rel = rel, final = final, top = top, family_diet = meta$Family_Diet)
}

step_relabund <- function(cfg, ctx) {
  out <- cfg$out_dir

  # ================================ FAMILY ======================================
  fam <- relabund_prepare(cfg, ctx, "family")
  top_families <- fam$top
  bact_cols <- setdiff(names(fam$final), c("Sample", "Family_Diet", "Species", "Animal", "BioProject", "Other"))
  fam_summary <- fam$final %>% select(Family_Diet, all_of(bact_cols)) %>% group_by(Family_Diet) %>%
    summarise(across(everything(), \(x) mean(x, na.rm = TRUE))) %>% ungroup() %>%
    pivot_longer(-Family_Diet, names_to = "Bacterial_Family", values_to = "Average_Relative_Abundance") %>%
    filter(Average_Relative_Abundance > 1) %>% arrange(Family_Diet, desc(Average_Relative_Abundance))
  write_csv(fam_summary, file.path(out, "Average_Rel_Abundance_Families.csv"))

  long_data <- fam$final %>%
    pivot_longer(cols = -c(Sample, Family_Diet, Species, Animal, BioProject), names_to = "Family", values_to = "Abundance") %>%
    mutate(Family = factor(Family, levels = c(top_families, "Other")))

  bright_families <- c("Aeromonadaceae", "Bacillaceae", "Bacteroidaceae", "Burkholderiaceae", "Chlamydiaceae",
                       "Clostridiaceae", "Enterobacteriaceae", "Enterococcaceae", "Fusobacteriaceae", "Hafniaceae",
                       "Helicobacteraceae", "Moraxellaceae", "Morganellaceae", "Mycoplasmataceae", "Pasteurellaceae",
                       "Peptostreptococcaceae", "Staphylococcaceae", "Streptococcaceae", "Yersiniaceae")
  n_bright <- sum(top_families %in% bright_families)
  bright_palette <- colorRampPalette(c(brewer.pal(8, "Set1"), brewer.pal(8, "Set1")))(n_bright)
  subtle_palette <- colorRampPalette(c("#CDFADB", "#F0C1E1", "#A5B68D", "#F4DEB3", "#C5D3E8", "#CBE2B5",
                                       "#E8C5E5", "#D6DAC8"))(length(top_families) - n_bright)
  family_colors <- c(); bi <- 1; si <- 1
  for (f in top_families) {
    if (f %in% bright_families) { family_colors[f] <- bright_palette[bi]; bi <- bi + 1 }
    else { family_colors[f] <- subtle_palette[si]; si <- si + 1 }
  }
  family_colors["Other"] <- "grey70"
  fixed <- c(Enterobacteriaceae = "#D62728", Clostridiaceae = "#FF7F0E", Streptococcaceae = "#8760d6",
             Enterococcaceae = "#17BECF", Helicobacteraceae = "#2b7ced", Mycoplasmataceae = "#20a10a",
             Hafniaceae = "#8C564B", Aeromonadaceae = "#AEC7E8", Morganellaceae = "#FF9896",
             Bacillaceae = "#ebeb36", Staphylococcaceae = "#ad4b75", Fusobacteriaceae = "#E377C2",
             Pasteurellaceae = "#f5bb1d", Corynebacteriaceae = "#FF4500", Lachnospiraceae = "#32CD32",
             Leuconostocaceae = "#C71585", Orbaceae = "#b6afed", Yersiniaceae = "#acad0c",
             Peptostreptococcaceae = "#edd9af", Bacteroidaceae = "#24bfa3", Burkholderiaceae = "#9467bd",
             Chlamydiaceae = "#8c564b", Moraxellaceae = "#e377c2")
  hit <- intersect(names(fixed), names(family_colors)); family_colors[hit] <- fixed[hit]

  p_fam_all <- ggplot(long_data, aes(x = Sample, y = Abundance, fill = Family)) +
    geom_col(width = 1) + facet_grid(. ~ Family_Diet, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = family_colors) + theme_bw(base_size = 12) +
    theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 10), axis.title.y = element_text(size = 12, face = "bold"),
          legend.title = element_text(size = 12, face = "bold"), legend.text = element_text(size = 10),
          legend.position = "right", strip.background = element_blank(),
          strip.text = element_text(size = 12, face = "bold", angle = 90)) +
    labs(y = "Relative Abundance (%)", fill = "Bacterial Family") + guides(fill = guide_legend(ncol = 1))
  save_plot(p_fam_all, "Relative_abundance_family_all", out, 20, 10, cfg)

  fam_avg <- long_data %>% group_by(Family_Diet, BioProject, Family) %>%
    summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop")
  p_fam_avg <- ggplot(fam_avg, aes(x = BioProject, y = Abundance, fill = Family)) +
    geom_col(width = 0.9) + facet_grid(. ~ Family_Diet, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = family_colors) + theme_bw(base_size = 12) +
    theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8), axis.title.x = element_blank(),
          axis.ticks.x = element_line(), axis.text.y = element_text(size = 10),
          axis.title.y = element_text(size = 12, face = "bold"), legend.title = element_text(size = 12, face = "bold"),
          legend.text = element_text(size = 10), legend.position = "right",
          strip.background = element_rect(fill = "grey90", color = NA),
          strip.text = element_text(angle = 90, size = 12, face = "bold")) +
    labs(y = "Mean Relative Abundance (%)", fill = "Bacterial Family") + guides(fill = guide_legend(ncol = 1))
  save_plot(p_fam_avg, "Relative_abundance_family_avg", out, cfg$relabund_family_avg_width, 10, cfg)

  # ================================ GENUS =======================================
  gen <- relabund_prepare(cfg, ctx, "genus")
  top_genera <- gen$top
  rel_wd <- gen$rel; rel_wd$Family_Diet <- gen$family_diet
  gen_summary <- rel_wd %>% group_by(Family_Diet) %>%
    summarise(across(everything(), \(x) mean(x, na.rm = TRUE))) %>% ungroup() %>%
    pivot_longer(-Family_Diet, names_to = "Taxon", values_to = "Average_Relative_Abundance") %>%
    filter(Average_Relative_Abundance > 1) %>% mutate(Taxonomic_Level = "Genus") %>%
    arrange(Family_Diet, desc(Average_Relative_Abundance))
  write_csv(gen_summary, file.path(out, "Average_Rel_Abundance_Genera.csv"))

  long_data_genus <- gen$final %>%
    pivot_longer(cols = -c(Sample, Family_Diet, Species, Animal, BioProject), names_to = "Genus", values_to = "Abundance") %>%
    mutate(Genus = factor(Genus, levels = c(top_genera, "Other")))
  genus_colors <- colorRampPalette(brewer.pal(9, "Set1"))(length(top_genera) + 1)
  names(genus_colors) <- c(top_genera, "Other"); genus_colors["Other"] <- "grey70"
  gfix <- c(Actinobacillus = "#f5bb1d", `Escherichia-Shigella` = "#D62728", Helicobacter = "#11289c",
            Cetobacterium = "#e377c2", Bacillus = "#bcbd22", Lactococcus = "#49f2ce", Mycoplasma = "#ff1493",
            Enterococcus = "#17becf", `Burkholderia-Caballeronia-Paraburkholderia` = "#2ca02c",
            Clostridium_sensu_stricto_1 = "#ff7f0e", Candidatus_Arthromitus = "#8c564b", Ureaplasma = "#3182bd",
            Proteus = "#FF9896", Streptococcus = "#6a3d9a", Corynebacterium = "#b10026", Morganella = "#fdae61",
            Staphylococcus = "#8b008b", Photobacterium = "#0b64bf", Paraclostridium = "#543005", Orbus = "#a6d96a",
            Edwardsiella = "#8b0000", `Hafnia-Obesumbacterium` = "#1b9e77", Bacteroides = "#00bfc4",
            Serratia = "#fdb462", Romboutsia = "#afaaf0")
  hit <- intersect(names(gfix), names(genus_colors)); genus_colors[hit] <- gfix[hit]

  p_gen_all <- ggplot(long_data_genus, aes(x = Sample, y = Abundance, fill = Genus)) +
    geom_col(width = 1) + facet_grid(. ~ Family_Diet, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = genus_colors) + theme_bw(base_size = 12) +
    theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 10), axis.title.y = element_text(size = 12, face = "bold"),
          legend.title = element_text(size = 12, face = "bold"), legend.text = element_text(size = 10, face = "italic"),
          legend.position = "right", strip.background = element_blank(),
          strip.text = element_text(angle = 90, size = 10, face = "bold")) +
    labs(y = "Relative Abundance (%)", fill = "Genus") + guides(fill = guide_legend(ncol = 1))
  save_plot(p_gen_all, "Relative_abundance_genus_all", out, 20, 10, cfg)

  # FIX: 160 script used `long_data_genus_avg` from a commented-out block (stale
  # workspace object); 250 script's definition is used for both datasets.
  long_data_genus_avg <- long_data_genus %>% group_by(BioProject, Family_Diet, Genus) %>%
    summarise(Abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(Family_Diet = factor(Family_Diet, levels = names(family_diet_colors)))
  strip_fills <- family_diet_colors[levels(droplevels(long_data_genus_avg$Family_Diet))]
  abundance_genus_avg <- ggplot(long_data_genus_avg, aes(x = BioProject, y = Abundance, fill = Genus)) +
    geom_col(width = 0.9) +
    facet_grid2(. ~ Family_Diet, scales = "free_x", space = "free_x",
                strip = strip_themed(background_x = elem_list_rect(fill = unname(strip_fills), color = NA))) +
    scale_fill_manual(values = genus_colors) + theme_bw(base_size = 14) +
    theme(plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 10, unit = "pt"),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8), axis.title.x = element_blank(),
          axis.ticks.x = element_line(), axis.text.y = element_text(size = 12),
          axis.title.y = element_text(size = 14, face = "bold"), legend.title = element_text(size = 14, face = "bold"),
          legend.text = element_text(size = 11, face = "italic", lineheight = 1.5), legend.position = "right",
          legend.key.size = unit(0.4, "cm"), legend.spacing.y = unit(0.2, "cm"), legend.box.spacing = unit(0.2, "cm"),
          strip.text.x = element_text(angle = 90, size = 10, face = "bold", color = "black")) +
    labs(y = "Mean Relative Abundance (%)", fill = "Genus") +
    guides(fill = guide_legend(ncol = 1, keyheight = unit(0.4, "cm"), keywidth = unit(0.4, "cm")))
  save_plot(abundance_genus_avg, "Relative_abundance_genus_avg", out, 12, 8, cfg)
  stash_plot(cfg, abundance_genus_avg, "abundance_genus_avg")
  invisible(NULL)
}
