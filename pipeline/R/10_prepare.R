# =============================================================================
# STEP prepare
# Inputs : ConQuR-corrected OTU table, taxonomy.tsv, tree.nwk, metadata
# Outputs: intermediate/otu_table_statistics*.csv, intermediate/tree_filtered.nwk,
#          intermediate/df_taxa_metadata_<ds>.csv, rarefaction_cutoff_justification.csv,
#          statistics/bioproject_summary_stats.csv, species_diet_table.csv,
#          species_familydiet_table.csv, bat_species_diet_summary.csv,
#          alpha_rarefaction_by_diet.*
# Source : working script lines 1-662 (160) / 1-661 (250)
# =============================================================================

calculate_otu_stats <- function(otu_table, table_name = "OTU_Table") {
  sample_sums <- colSums(otu_table)
  feature_sums <- rowSums(otu_table)
  data.frame(
    Metric = c("Number of samples", "Number of features", "Total frequency",
               "Median frequency per sample", "3rd quartile frequency per sample",
               "Mean frequency per sample", "Median frequency per feature",
               "3rd quartile frequency per feature", "Mean frequency per feature"),
    Value = c(ncol(otu_table), nrow(otu_table), sum(otu_table),
              median(sample_sums), quantile(sample_sums, 0.75), mean(sample_sums),
              median(feature_sums), quantile(feature_sums, 0.75), mean(feature_sums)),
    Table = table_name
  )
}

generate_rarefaction_table <- function(depths_vector, output_dir, max_depth, step_size) {
  total <- length(depths_vector)
  thresholds <- seq(0, max_depth, by = step_size)
  retained <- sapply(thresholds, function(d) sum(depths_vector >= d))
  stats_df <- data.frame(
    Rarefaction_Depth = thresholds, Samples_Before = total, Samples_After = retained,
    Samples_Lost = total - retained, Percent_Retained = round(retained / total * 100, 2)
  )
  write.csv(stats_df, file.path(output_dir, "rarefaction_cutoff_justification.csv"), row.names = FALSE)
  stats_df
}

export_bioproject_summary <- function(data, output_filename) {
  s1 <- data %>% count(bioproject, sample_type) %>% mutate(Category = "sample_type") %>%
    rename(Value = sample_type, Count = n)
  s2 <- data %>% count(bioproject, Diet_type) %>% mutate(Category = "Diet_type") %>%
    rename(Value = Diet_type, Count = n)
  s3 <- data %>% count(bioproject, Family_Diet) %>% mutate(Category = "Family_Diet") %>%
    rename(Value = Family_Diet, Count = n)
  s4 <- data %>% count(bioproject, taxonomic_species) %>% mutate(Category = "taxonomic_species") %>%
    rename(Value = taxonomic_species, Count = n)
  out <- bind_rows(s1, s2, s3, s4) %>% select(bioproject, Category, Value, Count) %>%
    arrange(bioproject, Category)
  write.csv(out, output_filename, row.names = FALSE)
  out
}

genus_to_fam <- data.frame(
  genus = c("Artibeus", "Brachyphylla", "Carollia", "Cynopterus", "Desmodus",
            "Eptesicus", "Erophylla", "Eumops", "Hipposideros", "Leptonycteris",
            "Miniopterus", "Monophyllus", "Mormoops", "Myotis", "Noctilio",
            "Nyctalus", "Ptenochirus", "Pteronotus", "Rhinolophus", "Rousettus",
            "Tadarida", "Vespertilio"),
  bat_family = c("Phyllostomidae", "Phyllostomidae", "Phyllostomidae", "Pteropodidae",
                 "Phyllostomidae", "Vespertilionidae", "Phyllostomidae", "Molossidae",
                 "Hipposideridae", "Phyllostomidae", "Miniopteridae", "Phyllostomidae",
                 "Mormoopidae", "Vespertilionidae", "Noctilionidae", "Vespertilionidae",
                 "Pteropodidae", "Mormoopidae", "Rhinolophidae", "Pteropodidae",
                 "Molossidae", "Vespertilionidae"),
  stringsAsFactors = FALSE
)

clean_diet_metadata <- function(df) {
  df %>%
    mutate(
      diet_1 = trimws(diet_1),
      diet_2 = trimws(diet_2),
      diet_combined = case_when(
        is.na(diet_2) | diet_2 == "" | diet_2 == "NA" ~ diet_1,
        TRUE ~ paste(diet_1, diet_2, sep = "_")
      )
    ) %>%
    mutate(diet_combined = case_when(
      diet_combined %in% c("Fruit", "Fruits", "Fruits.") ~ "Fruit",
      diet_combined %in% c("Fish", "Fishes", "Fishes.") ~ "Fish",
      diet_combined %in% c("Insect", "Insects", "Insectivore") ~ "Insect",
      TRUE ~ diet_combined
    )) %>%
    mutate(diet_group = case_when(
      diet_combined %in% c("Fruit_Flower", "Fruit_Nectar") ~ "Fruit_Flower",
      diet_combined %in% c("Fruit_Insect", "Fruit_Arthropod") ~ "Fruit_Arthropod",
      diet_combined %in% c("Fruit_Leaves", "Fruit_Foliage") ~ "Fruit_Foliage",
      diet_combined %in% c("Blood_Blood") ~ "Blood",
      diet_combined %in% c("Insect_Insect", "Insect_Arachnid", "Insect_Vertebrate") ~ "Arthropod",
      diet_combined %in% c("Insect_Fish") ~ "Arthropod_Fish",
      diet_combined %in% c("Fish_Insect") ~ "Fish_Arthropod",
      diet_combined %in% c("Fish_Crustacean") ~ "Fish_Crustacean",
      diet_combined %in% c("Nectar_Pollen") ~ "Flower",
      diet_combined %in% c("Pollen_Insect") ~ "Flower_Arthropod",
      TRUE ~ diet_combined
    )) %>%
    mutate(diet_group_higher = case_when(
      diet_group == "Flower" ~ "Florivorous",
      diet_group == "Arthropod" ~ "Arthropodophagous",
      diet_group == "Fish" ~ "Carnivorous",
      diet_group == "Blood" ~ "Sanguivorous",
      diet_group %in% c("Fruit", "Fruit_Foliage", "Fruit_Flower", "Fruit_Nectar") ~ "Frugivorous",
      diet_group %in% c("Arthropod_Fish", "Fish_Arthropod", "Fish_Crustacean") ~ "Carnivorous",
      diet_group %in% c("Flower_Arthropod", "Fruit_Arthropod") ~ "Omnivorous",
      diet_group %in% c("Blood_Blood") ~ "Sanguivorous",
      TRUE ~ NA_character_
    )) %>%
    mutate(
      cw_assumed = str_remove(captive_wild, "_probably"),
      cw_familydiet = paste(cw_assumed, diet_group, sep = "_"),
      cw_familydiet_sampletype = paste(cw_assumed, diet_group, sample_type, sep = "_")
    )
}

step_prepare <- function(cfg) {
  out <- cfg$out_dir
  inter <- dir_create(out, "intermediate")
  stat_dir <- dir_create(out, "statistics")

  taxonomy_df <- read.delim(cfg$input$taxonomy, row.names = 1, check.names = FALSE)
  otu_table_original <- read.delim(cfg$input$otu_corrected, row.names = 1, check.names = FALSE)
  otu_table <- otu_table_original
  tree_file <- read.tree(cfg$input$tree)

  # ---- OTU table statistics (incl. effect of global filtering) ----------------
  stats_list <- list(calculate_otu_stats(otu_table, "OTU_Table"))
  if (file.exists(cfg$input$otu_filtered_after)) {
    stats_list[[2]] <- calculate_otu_stats(
      read.delim(cfg$input$otu_filtered_after, row.names = 1, check.names = FALSE),
      "OTU_Table_Filtered_After")
  }
  if (file.exists(cfg$input$otu_filtered_before)) {
    stats_list[[3]] <- calculate_otu_stats(
      read.delim(cfg$input$otu_filtered_before, row.names = 1, check.names = FALSE),
      "OTU_Table_Filtered_Before")
  }
  write.csv(stats_list[[1]], file.path(inter, "otu_table_statistics.csv"), row.names = FALSE)
  if (length(stats_list) >= 2) write.csv(stats_list[[2]], file.path(inter, "otu_table_statistics_filtered_after.csv"), row.names = FALSE)
  if (length(stats_list) >= 3) write.csv(stats_list[[3]], file.path(inter, "otu_table_statistics_filtered_before.csv"), row.names = FALSE)
  print(bind_rows(stats_list))

  # ---- aggregate to full-taxonomy-string level (genus-level table) ------------
  taxonomic <- taxonomy_df[, 1]
  otu_table$bac_tax_group <- taxonomic[match(rownames(otu_table), rownames(taxonomy_df))]
  otu_tax <- aggregate(. ~ bac_tax_group, data = otu_table, FUN = sum)
  rownames(otu_tax) <- otu_tax$bac_tax_group
  otu_tax$bac_tax_group <- NULL
  otu_tax <- otu_tax[!grepl("^d__Archaea;", rownames(otu_tax)), ]
  otu_tax <- as.data.frame(t(otu_tax))

  # ---- filtered tree (tips shared by OTU table, taxonomy, tree) ----------------
  otu_mat <- as.matrix(t(otu_table_original))
  tax_mat <- as.matrix(taxonomy_df)
  common_taxa <- Reduce(intersect, list(colnames(otu_mat), rownames(tax_mat), tree_file$tip.label))
  cat("OTU taxa:", ncol(otu_mat), "| taxonomy:", nrow(tax_mat), "| tree tips:",
      length(tree_file$tip.label), "| common:", length(common_taxa), "\n")
  tree_filtered <- keep.tip(tree_file, common_taxa)
  write.tree(tree_filtered, file.path(inter, "tree_filtered.nwk"))

  # ---- merge with metadata ------------------------------------------------------
  metadata <- read.delim(cfg$input$metadata, row.names = 1, check.names = FALSE)
  if ("reads" %in% colnames(metadata)) {
    metadata <- metadata[metadata$reads != "single", ]
    message("Filtered metadata for 'single' reads. Remaining rows: ", nrow(metadata))
  } else warning("'reads' column not found in metadata.")

  df <- merge(otu_tax, metadata, by = "row.names")
  rownames(df) <- df$Row.names
  df$Row.names <- NULL

  # ---- quality filters: duplicates, read depth --------------------------------
  abundance_cols <- grep("^d__", colnames(df), value = TRUE)
  is_dup <- duplicated(df[, abundance_cols])
  message("Duplicate samples (identical counts) removed: ", sum(is_dup))
  df <- df[!is_dup, ]

  sample_sums <- rowSums(df[, abundance_cols])
  generate_rarefaction_table(sample_sums, out, cfg$rarefaction_table_max, cfg$rarefaction_table_step)

  keep_samples <- sample_sums >= cfg$min_reads
  message("Samples with < ", cfg$min_reads, " reads removed: ", sum(!keep_samples),
          " | remaining: ", sum(keep_samples))
  df <- df[keep_samples, ]
  if (nrow(df) == 0) stop("All samples were filtered out.")

  # ---- metadata cleaning ----------------------------------------------------------
  df <- clean_diet_metadata(df)
  if ("family" %in% colnames(df))  colnames(df)[colnames(df) == "family"]  <- "taxonomic_family"
  if ("genus" %in% colnames(df))   colnames(df)[colnames(df) == "genus"]   <- "taxonomic_genus"
  if ("species" %in% colnames(df)) colnames(df)[colnames(df) == "species"] <- "taxonomic_species"
  df$Diet_type <- df$diet_group
  df$Diet_type_higher <- df$diet_group_higher
  print(table(df$Diet_type))

  df_metadata <- df %>%
    rownames_to_column("sample_id") %>%
    rename(index = sample_id, Common.name_Species = common_name, Diet_type = Diet_type) %>%
    mutate(taxonomic_genus = trimws(taxonomic_genus)) %>%
    left_join(genus_to_fam, by = c("taxonomic_genus" = "genus")) %>%
    mutate(
      bat_family = ifelse(is.na(bat_family), "Unknown", bat_family),
      Family_Diet = paste(bat_family, Diet_type, sep = "_"),
      cw_familydiet = paste(cw_assumed, Family_Diet, sep = "_")
    )
  print(table(df_metadata$bat_family, useNA = "ifany"))
  message("Final samples: ", nrow(df_metadata))

  df_csv <- file.path(inter, paste0("df_taxa_metadata_", cfg$dataset, ".csv"))
  write.csv(df_metadata, df_csv, row.names = FALSE)

  # ---- summary tables ---------------------------------------------------------------
  export_bioproject_summary(df_metadata, file.path(stat_dir, "bioproject_summary_stats.csv"))

  species_diet_table <- df_metadata %>%
    group_by(taxonomic_species, diet_1, diet_2, Diet_type, Diet_type_higher) %>%
    summarise(Sample_size = n(), .groups = "drop") %>%
    arrange(taxonomic_species, Diet_type, Diet_type_higher)
  write.csv(species_diet_table, file.path(stat_dir, "species_diet_table.csv"), row.names = FALSE)

  # FIX: 250 script wrote species_diet_table into species_familydiet_table.csv
  species_familydiet_table <- df_metadata %>%
    group_by(taxonomic_species, Family_Diet) %>%
    summarise(Sample_size = n(), .groups = "drop") %>%
    arrange(taxonomic_species, Family_Diet)
  write.csv(species_familydiet_table, file.path(stat_dir, "species_familydiet_table.csv"), row.names = FALSE)

  # FIX: 160 script wrote an undefined object `summary_table`; this is the
  # species x Diet_type count table it was computing just above.
  bat_species_diet_summary <- df_metadata %>%
    group_by(taxonomic_species, Diet_type) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(taxonomic_species, Diet_type)
  write.csv(bat_species_diet_summary, file.path(stat_dir, "bat_species_diet_summary.csv"), row.names = FALSE)

  # ---- rarefaction curves -------------------------------------------------------------
  otu_matrix <- as.matrix(df[, abundance_cols]); class(otu_matrix) <- "numeric"
  rare_data <- rarecurve(otu_matrix, step = 100, label = FALSE, tidy = TRUE)
  rare_data$Site <- as.character(rare_data$Site)
  meta_lookup <- df %>% rownames_to_column("Site") %>% select(Site, Diet_type)
  rare_plot_data <- left_join(rare_data, meta_lookup, by = "Site")
  p_rare <- ggplot(rare_plot_data, aes(x = Sample, y = Species, group = Site, color = Diet_type)) +
    geom_line(alpha = 0.7, linewidth = 0.5) +
    geom_vline(xintercept = cfg$rarefaction_depth, linetype = "dotted", color = "red", linewidth = 0.8) +
    scale_color_manual(values = diet_colors) +
    scale_x_continuous(limits = c(0, 10000), breaks = seq(0, 10000, by = 1000)) +
    theme_bw() +
    labs(title = paste0("Alpha Rarefaction Curves by Diet (", cfg$read_length_label, ")"),
         x = "Sequencing Depth (Reads)", y = "Observed Features (ASVs)", color = "Diet Group") +
    theme(panel.grid.minor = element_blank(), legend.position = "right")
  save_plot(p_rare, "alpha_rarefaction_by_diet", out, 12, 8, cfg, bg = "white")

  invisible(df_csv)
}

# -----------------------------------------------------------------------------
# Shared analysis context used by downstream steps (rebuilt from the saved CSV,
# exactly as the working script re-read output/df_taxa_metadata_<ds>.csv).
# -----------------------------------------------------------------------------
load_context <- function(cfg) {
  inter <- file.path(cfg$out_dir, "intermediate")
  df_csv <- file.path(inter, paste0("df_taxa_metadata_", cfg$dataset, ".csv"))
  if (!file.exists(df_csv)) stop("Run the 'prepare' step first (missing ", df_csv, ")")

  df_input <- suppressMessages(read_csv(df_csv, show_col_types = FALSE))

  community_matrix <- df_input %>% select(starts_with("d__Bacteria"))
  metadata_sub <- df_input %>% select(-starts_with("d__Bacteria"))
  rownames(community_matrix) <- df_input$index
  rownames(metadata_sub) <- df_input$index

  set.seed(cfg$seed)
  community_matrix <- rrarefy(community_matrix, cfg$rarefaction_depth)

  otu_table_original <- read.delim(cfg$input$otu_corrected, row.names = 1, check.names = FALSE)
  taxonomy_df <- read.delim(cfg$input$taxonomy, row.names = 1, check.names = FALSE)
  tree_file <- read.tree(cfg$input$tree)
  tree_filtered <- read.tree(file.path(inter, "tree_filtered.nwk"))

  meta_df <- as.data.frame(metadata_sub)
  rownames(meta_df) <- meta_df$index

  # NOTE: phyloseq object uses the *unrarefied* ConQuR-corrected ASV counts
  # (as in the working script); beta diversity and Dunn tests use it.
  physeq <- phyloseq(
    otu_table(as.matrix(t(otu_table_original)), taxa_are_rows = FALSE),
    tax_table(as.matrix(taxonomy_df)),
    sample_data(meta_df),
    phy_tree(tree_filtered)
  )

  # `data` as used by the relative-abundance / RF sections
  data <- df_input %>% mutate(Family_Diet = paste(bat_family, Diet_type, sep = "_"))
  data <- data[!duplicated(data[, grep("^d__", names(data), value = TRUE)]), ]

  list(df_input = df_input, community_matrix = community_matrix, metadata_sub = metadata_sub,
       meta_df = meta_df, physeq = physeq, otu_table_original = otu_table_original,
       taxonomy_df = taxonomy_df, tree_file = tree_file, data = data)
}
