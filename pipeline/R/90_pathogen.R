# =============================================================================
# STEP pathogen
# BLAST nt pathogen screening (top 50 hits per read), genus and species level.
# Inputs : per-sample BLAST CSVs + slim metadata from Julia's shared folder
#          (2_Analysis/pathogen_screening_Julia/shared_folder/data/), read in place.
#          BLAST itself is not rerun.
# Outputs: _PATHOGEN/Genus and _PATHOGEN/Species: log10(reads) and relative-
#          abundance heatmaps (with family/diet bars), prevalence tables.
# Source : Julia's Final_Genus_160_250.R / Final_Species_160_250.R (Aug 2026);
#          logic unchanged. FIX: genus list spelled "Pseuddomonas" in the shared
#          copy; corrected (Julia's results were made with the correct spelling).
#          Relative abundance = pathogen reads / reads with a passing BLAST hit.
# =============================================================================

pathogen_genera <- c(
  "Anaplasma", "Bartonella", "Bacillus", "Borrelia", "Campylobacter",
  "Clostridium", "Clostridioides", "Coxiella", "Leptospira", "Listeria",
  "Neorickettsia", "Pasteurella", "Rickettsia", "Salmonella", "Shigella",
  "Staphylococcus", "Vibrio", "Yersinia", "Brucella", "Acinetobacter",
  "Citrobacter", "Corynebacterium", "Enterobacter", "Enterococcus",
  "Escherichia", "Hafnia", "Helicobacter", "Klebsiella", "Kluyvera",
  "Morganella", "Moraxella", "Mycobacterium", "Mycoplasma",
  "Paeniclostridium", "Proteus", "Plesiomonas", "Pseudomonas", "Rhodococcus",
  "Serratia", "Aeromonas", "Stenotrophomonas", "Streptococcus", "Ureaplasma",
  "Elizabethkingia"
)

pathogen_species <- paste(
  c("Anaplasma", "Bartonella", "Bartonella", "Bartonella", "Bartonella", "Bacillus", "Borrelia", "Borrelia",
    "Borrelia", "Campylobacter", "Clostridium", "Clostridium", "Clostridioides", "Coxiella", "Leptospira",
    "Leptospira", "Listeria", "Neorickettsia", "Pasteurella", "Pasteurella", "Rickettsia", "Rickettsia",
    "Rickettsia", "Rickettsia", "Rickettsia", "Rickettsia", "Rickettsia", "Salmonella", "Salmonella",
    "Salmonella", "Salmonella", "Shigella", "Shigella", "Shigella", "Staphylococcus", "Yersinia", "Yersinia",
    "Brucella", "Bacillus", "Citrobacter", "Citrobacter", "Corynebacterium", "Corynebacterium",
    "Corynebacterium", "Enterobacter", "Enterobacter", "Enterococcus", "Enterococcus", "Enterococcus",
    "Enterococcus", "Enterococcus", "Enterococcus", "Enterococcus", "Escherichia", "Escherichia", "Hafnia",
    "Klebsiella", "Klebsiella", "Klebsiella", "Kluyvera", "Lactococcus", "Morganella", "Moraxella",
    "Mycobacterium", "Mycobacterium", "Mycoplasma", "Mycoplasma", "Paeniclostridium", "Proteus", "Proteus",
    "Plesiomonas", "Pseudomonas", "Pseudomonas", "Rhodococcus", "Rhodococcus", "Serratia", "Serratia",
    "Serratia", "Staphylococcus", "Staphylococcus", "Staphylococcus", "Aeromonas", "Stenotrophomonas",
    "Streptococcus", "Streptococcus", "Elizabethkingia"),
  c("phagocytophilum", "tamiae", "clarridgeiae", "henselae", "koehlerae", "anthracis", "burgdorferi", "fainii",
    "hermsii", "jejuni", "botulinum", "perfringens", "difficile", "burnetii", "interrogans", "santarosai",
    "monocytogenes", "risticii", "multocida", "pneumotropica", "conorii", "rickettsii", "parkeri", "amblyommii",
    "rhipicephali", "slovaca", "raoultii", "enterica", "Enteritidis", "Typhimurium", "Typhi", "flexneri",
    "sonnei", "boydii", "aureus", "enterocolitica", "pseudotuberculosis", "nosferati", "cereus", "freundii",
    "amalonaticus", "diphtheriae", "ulcerans", "jeikeium", "bugandensis", "cancerogenus", "avium",
    "casseliflavus", "durans", "faecalis", "faecium", "gallinarum", "hirae", "fergusonii", "hermannii", "alvei",
    "aerogenes", "oxytoca", "pneumoniae", "georgiana", "garvieae", "morganii", "osloensis", "mucogenicum",
    "septicum", "pneumoniae", "hemohominis", "sordellii", "mirabilis", "vulgaris", "shigelloides", "aeruginosa",
    "stutzeri", "erythropolis", "hoagii", "marcescens", "liquefaciens", "ficaria", "epidermidis", "saprophyticus",
    "simulans", "hydrophila", "maltophilia", "salivarius", "sanguinis", "anophelis"))

patho_fam_colors <- c(
  "Hipposideridae" = "#332288", "Miniopteridae" = "#117733", "Molossidae" = "#44AA99",
  "Mormoopidae" = "#88CCEE", "Noctilionidae" = "#DDCC77", "Phyllostomidae" = "#CC6677",
  "Pteropodidae" = "#AA4499", "Rhinolophidae" = "#882255", "Vespertilionidae" = "#999933")
patho_diet_colors <- c(
  "Arthropod" = "#E69F00", "Arthropod_Fish" = "#76AFB5", "Blood" = "#26A7A7", "Fish_Arthropod" = "#50B562",
  "Fish_Crustacean" = "#D5D74E", "Flower" = "#1A7EA5", "Flower_Arthropod" = "#8E643B",
  "Fruit_Arthropod" = "#D1694A", "Fruit_Flower" = "#9E5E81", "Fruit_Foliage" = "#000000")

patho_anno_bar <- function(anno_df, x_col, fill_col, fill_colors, legend_title, y_label) {
  ggplot(anno_df, aes(x = factor(.data[[x_col]]), y = 1, fill = .data[[fill_col]])) +
    geom_tile() + scale_fill_manual(name = legend_title, values = fill_colors) +
    scale_x_discrete(breaks = NULL, expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), position = "right") + labs(y = y_label) + theme_void() +
    theme(legend.position = "right", legend.justification = c(0, 0.5),
          legend.title = element_text(face = "bold", size = 13),
          legend.text = element_text(size = 12, face = if (legend_title == "Bat Family") "italic" else "plain"),
          legend.key.size = unit(0.4, "cm"),
          axis.title.y.right = element_text(size = 10, face = "bold", angle = 0, vjust = 0.5,
                                            margin = ggplot2::margin(l = 5)),
          plot.margin = ggplot2::margin(0, 0, 0, 0))
}

patho_prevalence <- function(counts, taxon, group_var, sample_key_df, key_col) {
  n_per <- sample_key_df %>% rename(group = all_of(key_col)) %>% count(group, name = "n_samples")
  counts %>%
    left_join(sample_key_df %>% select(sample, group = all_of(key_col)), by = "sample") %>%
    group_by(group, .data[[taxon]]) %>%
    summarise(n_positive = n_distinct(sample[reads > 0]), total_reads = sum(reads, na.rm = TRUE),
              mean_rel_abund = mean(if_else(is.na(rel_abund), 0, rel_abund), na.rm = TRUE), .groups = "drop") %>%
    left_join(n_per, by = "group") %>%
    mutate(prevalence = n_positive / n_samples, mean_rel_abund_pct = mean_rel_abund * 100) %>%
    select(group, all_of(taxon), n_samples, n_positive, prevalence, total_reads, mean_rel_abund_pct) %>%
    rename(!!sym(group_var) := group) %>%
    arrange(!!sym(group_var), desc(total_reads), .data[[taxon]])
}

read_blast_dir <- function(dir) {
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  if (!length(files)) stop("No BLAST csv files in ", dir)
  lapply(files, function(f) {
    read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) %>%
      mutate(across(everything(), as.character),
             sample = sub("_deblur$", "", tools::file_path_sans_ext(basename(f))))
  }) %>% bind_rows() %>%
    mutate(across(c(pident, length, qcovs, evalue, bitscore), as.numeric))
}

#' One level ("genus" or "species") for one dataset; mirrors Julia's main loop.
pathogen_level <- function(cfg, level, blast_df, metadata, out_dir) {
  label <- paste(cfg$dataset, "bp"); tag <- cfg$dataset
  taxon <- if (level == "genus") "Genus" else "binomial"
  filtered <- blast_df %>% filter(pident >= 97, qcovs >= 90, evalue <= 1e-10, length >= 100)
  message(sprintf("  [%s] retained %d hits across %d samples after BLAST filtering", level, nrow(filtered),
                  n_distinct(filtered$sample)))
  top_hits <- filtered %>% group_by(sample, qseqid) %>% slice_max(bitscore, n = 50, with_ties = FALSE) %>% ungroup()
  if (level == "genus") {
    top_hits <- top_hits %>% mutate(Genus = str_extract(sscinames, "^[A-Za-z]+")) %>%
      filter(!str_detect(sscinames, "(?i)^(uncultured|unclassified|synthetic|vector)"))
    hits <- top_hits %>% filter(Genus %in% pathogen_genera)
  } else {
    top_hits <- top_hits %>% mutate(Genus = word(sscinames, 1), Species = word(sscinames, 2),
                                    binomial = paste(Genus, Species)) %>%
      filter(!str_detect(sscinames, "(?i)^(uncultured|unclassified|synthetic|vector)"))
    hits <- top_hits %>% filter(binomial %in% pathogen_species)
  }
  hits <- hits %>% group_by(sample, qseqid) %>% slice_max(bitscore, n = 1, with_ties = FALSE) %>% ungroup()
  hits$tx <- hits[[taxon]]
  counts <- hits %>% count(sample, tx, name = "reads")
  levels_t <- sort(unique(counts$tx[counts$reads > 0]))
  if (!length(levels_t)) stop("No pathogenic taxa detected for ", label)
  counts$tx <- factor(counts$tx, levels = levels_t)
  totals <- top_hits %>% group_by(sample) %>% summarise(total_reads = n_distinct(qseqid), .groups = "drop")
  counts <- counts %>% left_join(totals, by = "sample") %>% mutate(rel_abund = reads / total_reads)
  keep <- counts %>% group_by(sample) %>% summarise(tot = sum(reads, na.rm = TRUE), .groups = "drop") %>%
    filter(tot > 0) %>% pull(sample)
  counts <- counts %>% filter(sample %in% keep)
  meta_f <- metadata %>% filter(sampleid %in% keep)

  # clustering of samples (Bray on log10 reads, Ward.D2)
  all_samples <- meta_f %>% pull(sampleid) %>% unique()
  cm <- counts %>% mutate(reads_log = log10(reads + 1)) %>% select(sample, tx, reads_log) %>%
    complete(sample = all_samples, tx, fill = list(reads_log = 0)) %>%
    pivot_wider(names_from = tx, values_from = reads_log, values_fill = 0)
  mat <- cm %>% select(-sample) %>% as.matrix(); rownames(mat) <- cm$sample
  zero <- rowSums(mat) == 0; mnz <- mat[!zero, , drop = FALSE]
  d <- tryCatch(vegan::vegdist(mnz, method = "bray"), error = function(e) dist(mnz))
  if (any(!is.finite(as.matrix(d)))) d <- dist(mnz)
  hc <- hclust(d, method = "ward.D2")
  ord_names <- c(rownames(mnz)[hc$order], rownames(mat)[zero])
  ord <- setNames(seq_along(ord_names), ord_names)

  sample_key <- counts %>% distinct(sample) %>%
    left_join(meta_f %>% select(sample = sampleid, bat_family, diet = Diet_type), by = "sample") %>%
    mutate(sample_order = ord[sample]) %>% arrange(sample_order)
  plot_df <- counts %>% left_join(sample_key, by = "sample") %>%
    complete(nesting(sample, sample_order), tx, fill = list(reads = 0, rel_abund = NA, total_reads = NA_real_))
  if (level == "species") plot_df <- plot_df %>% group_by(sample) %>% fill(sample_order, .direction = "downup") %>% ungroup()
  plot_df <- plot_df %>% mutate(tx = factor(tx, levels = levels_t),
                                reads_plot = if_else(reads == 0, NA_real_, log10(as.double(reads) + 1)))

  fam_bar <- patho_anno_bar(sample_key %>% select(sample_order, bat_family), "sample_order", "bat_family",
                            patho_fam_colors, "Bat Family", "Family")
  diet_bar <- patho_anno_bar(sample_key %>% select(sample_order, diet), "sample_order", "diet",
                             patho_diet_colors, "Diet", "Diet")
  shared_theme <- theme(legend.position = "right", legend.box.margin = ggplot2::margin(0, 0, 0, 20),
                        legend.text = element_text(size = 12), legend.title = element_text(face = "bold", size = 13))
  ylab <- if (level == "genus") "Genus" else "Species"
  base_theme <- theme_bw(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
          axis.text.y = element_text(face = if (level == "species") "italic" else "plain"),
          panel.grid = element_blank(), plot.title = element_text(face = "bold"),
          plot.margin = ggplot2::margin(0, 5, 0, 5))
  hm <- ggplot(plot_df, aes(x = factor(sample_order), y = tx, fill = reads_plot)) +
    geom_tile(color = NA, linewidth = 0.3) +
    scale_fill_viridis_c(name = "log10(reads+1)", option = "C", na.value = "grey90") +
    scale_x_discrete(breaks = NULL) + scale_y_discrete(limits = rev(levels_t)) + base_theme +
    labs(y = ylab, title = sprintf("Potential Pathogenic %s (%s)", if (level == "genus") "Genera" else "Species", label))
  rel <- ggplot(plot_df, aes(x = factor(sample_order), y = tx, fill = rel_abund)) +
    geom_tile(color = NA, linewidth = 0.3) +
    scale_fill_viridis_c(name = "Relative\nAbundance", option = "C", na.value = "grey90",
                         labels = scales::percent_format(accuracy = 0.1)) +
    scale_x_discrete(breaks = NULL) + scale_y_discrete(limits = rev(levels_t)) + base_theme +
    labs(y = ylab, title = sprintf("Relative Abundance of Pathogenic %s (%s)", if (level == "genus") "Genera" else "Species", label))
  h <- if (level == "genus") 11 else 14
  comb <- function(p) p / fam_bar / plot_spacer() / diet_bar +
    plot_layout(heights = c(1, 0.03, 0.003, 0.03), guides = "collect") & shared_theme
  save_plot(comb(hm), sprintf("pathogen_heatmap_top50_%s_%s", level, tag), out_dir, 16, h, cfg, formats = c("png", "pdf"))
  save_plot(comb(rel), sprintf("pathogen_rel_abund_heatmap_top50_%s_%s", level, tag), out_dir, 16, h, cfg, formats = c("png", "pdf"))
  stash_plot(cfg, list(heatmap = hm, rel = rel, fam_bar = fam_bar, diet_bar = diet_bar, plot_df = plot_df,
                       sample_key = sample_key), paste0("pathogen_", level))

  # prevalence tables (file names as in Julia's results)
  prev_in <- (if (level == "genus") plot_df else counts) %>% select(sample, tx, reads, rel_abund) %>% distinct()
  prev_in[[taxon]] <- prev_in$tx; prev_in$tx <- NULL
  pf <- patho_prevalence(prev_in, taxon, "bat_family", sample_key %>% select(sample, bat_family), "bat_family")
  pd <- patho_prevalence(prev_in, taxon, "diet", sample_key %>% select(sample, diet), "diet")
  write.csv(pf, file.path(out_dir, "prevalence_by_bat_family.csv"), row.names = FALSE)
  write.csv(pd, file.path(out_dir, "prevalence_by_diet.csv"), row.names = FALSE)
  top1 <- function(df, g) df %>% group_by(.data[[g]]) %>% arrange(desc(total_reads), desc(prevalence), .by_group = TRUE) %>%
    slice(1) %>% ungroup() %>% arrange(.data[[g]]) %>%
    mutate(prevalence = round(prevalence, 3), mean_rel_abund_pct = round(mean_rel_abund_pct, 3))
  nm <- if (level == "genus") "genus" else "species"
  write.csv(top1(pf, "bat_family"), file.path(out_dir, paste0("top_", nm, "_by_bat_family.csv")), row.names = FALSE)
  write.csv(top1(pd, "diet"), file.path(out_dir, paste0("top_", nm, "_by_diet.csv")), row.names = FALSE)
  n_tot <- n_distinct(counts$sample)
  counts[[taxon]] <- counts$tx
  overall <- counts %>% group_by(.data[[taxon]]) %>%
    summarise(n_positive = n_distinct(sample[reads > 0]), total_reads = sum(reads, na.rm = TRUE),
              mean_rel_abund = mean(if_else(is.na(rel_abund), 0, rel_abund), na.rm = TRUE), .groups = "drop") %>%
    mutate(n_samples = n_tot, prevalence = round(n_positive / n_samples, 3), mean_rel_abund_pct = round(mean_rel_abund * 100, 3)) %>%
    select(all_of(taxon), n_samples, n_positive, prevalence, total_reads, mean_rel_abund_pct) %>%
    arrange(desc(total_reads), .data[[taxon]])
  write.csv(overall, file.path(out_dir, paste0("prevalence_overall_", nm, ".csv")), row.names = FALSE)
  if (level == "species") write.csv(data.frame(binomial = levels_t), file.path(out_dir, "detected_species_list.csv"), row.names = FALSE)
  write.csv(counts %>% select(-tx) %>% mutate(across(all_of(taxon), as.character)),
            file.path(out_dir, paste0("pathogen_", nm, "_counts_per_sample.csv")), row.names = FALSE)
  invisible(counts)
}

step_pathogen <- function(cfg, ctx = NULL) {
  p <- cfg$pathogen
  for (f in c(p$blast_dir, p$metadata)) if (!file.exists(f)) stop("Pathogen input missing: ", f)
  metadata <- read.csv(p$metadata, stringsAsFactors = FALSE)
  stopifnot(all(c("sampleid", "Diet_type", "bat_family") %in% colnames(metadata)))
  message("Reading BLAST CSVs from ", p$blast_dir)
  blast_df <- read_blast_dir(p$blast_dir)
  for (level in c("genus", "species")) {
    out_dir <- dir_create(cfg$out_dir, "_PATHOGEN", if (level == "genus") "Genus" else "Species")
    pathogen_level(cfg, level, blast_df, metadata, out_dir)
  }
  pathogen_figure(cfg)   # R/91_pathogen_figure.R
  invisible(NULL)
}
