# =============================================================================
# Shared configuration for the bat microbiome downstream pipeline.
# Dataset-specific files (config_160.R, config_250.R) call make_config() and
# override only what differs between read lengths.
# =============================================================================

make_config <- function(dataset, pipeline_root, ...) {
  analysis_root <- normalizePath(file.path(pipeline_root, ".."), winslash = "/")
  data_dir <- file.path(analysis_root, "variable_importance", dataset, "data")

  cfg <- list(
    dataset = dataset,
    read_length_label = paste0(dataset, "bp"),

    # ---- inputs (read in place, never modified) ------------------------------
    input = list(
      otu_corrected       = file.path(data_dir, "otu_table_corrected_bioproj_primer.txt"),
      otu_filtered_after  = file.path(data_dir, "otu_table_filtered_after_global_filter.txt"),
      otu_filtered_before = file.path(data_dir, "otu_table_filtered_before_global_filter.txt"),
      taxonomy            = file.path(data_dir, "taxonomy.tsv"),
      tree                = file.path(data_dir, "tree.nwk"),
      metadata            = file.path(data_dir, paste0("metadata_", dataset, "_20260430.txt"))
    ),

    # ---- outputs ---------------------------------------------------------------
    # out_dir mirrors the old output_bioproj_prim/ folder (same file names);
    # intermediate/ mirrors the old output/ folder.
    out_dir = file.path(pipeline_root, "output", dataset),

    # ---- core parameters ---------------------------------------------------------
    seed = 1000,
    min_reads = 5000,
    rarefaction_depth = 5000,
    rarefaction_table_max = 10000,
    rarefaction_table_step = 500,

    # PERMANOVA with covariates (Family_Diet + sample_type + captive_wild,
    # strata = bioproject). Old scripts differ: 160 used 999, 250 used 9999.
    # 2026-11-30: M asked for 999 everywhere while the pipeline is being
    # validated; 2026-12-01 final run: 9999 everywhere (M).
    permanova_covariate_perms = 9999,
    permanova_global_perms = 9999,       # also used for pairwise PERMANOVA (old script: pairwise used the default 999)
    permanova_elimination_perms = 9999,  # backward elimination + variance partitioning (old script: 999)

    # LMM / backward elimination (Tables S11-S15). Run for 160 only.
    run_lmm = FALSE,

    # Bioprojects that contain more than one Family_Diet group (working-script RF)
    multi_diet_bp = c("PRJEB47836", "PRJNA1012124", "PRJNA1096155",
                      "PRJNA602518", "PRJNA1025871"),
    # Family_Diet groups found in >1 bioproject with >= 10 samples
    multi_family_diet = c("Miniopteridae_Arthropod", "Noctilionidae_Fish_Arthropod",
                          "Phyllostomidae_Fruit_Arthropod", "Rhinolophidae_Arthropod",
                          "Vespertilionidae_Arthropod"),
    rf_min_diet_samples = 10,
    rf_min_bioprojects = 2,

    # Captive vs wild comparison groups
    cw_selected_groups = c("Captive_Phyllostomidae_Fruit_Arthropod",
                           "Wild_Phyllostomidae_Fruit_Arthropod",
                           "Captive_Vespertilionidae_Arthropod",
                           "Wild_Vespertilionidae_Arthropod"),

    # LOBOCV (SHAP script): bioprojects excluded from the cw "multi" accuracy
    mono_diet_bioproj = c("Florida_bats", "PRJNA508738", "PRJNA923401", "PRJNA506223"),

    # SHAP script used only 4 multi-diet bioprojects (no PRJNA1025871) and
    # unrarefied counts. Kept as-is; see README "open questions".
    shap_multi_diet_bp = c("PRJEB47836", "PRJNA1012124", "PRJNA1096155", "PRJNA602518"),
    shap_classes_for_importance = c("Miniopteridae_Arthropod", "Noctilionidae_Fish_Arthropod",
                                    "Phyllostomidae_Fruit_Arthropod", "Rhinolophidae_Arthropod",
                                    "Vespertilionidae_Arthropod"),
    shap_nsim = 50,
    lobocv_label_offset_all = -0.04,     # text position only (250 script: +0.125 / -0.06)
    lobocv_label_offset_multi = 0.12,

    # ---- pathogen screening (BLAST nt results from Julia; BLAST not rerun) ----
    pathogen = list(
      blast_dir = file.path(analysis_root, "pathogen_screening_Julia", "shared_folder", "data",
                            if (dataset == "160") "blast_nt_top50_data160bp/csv" else paste0("blast_nt_top50_data", dataset, "bp")),
      metadata  = file.path(analysis_root, "pathogen_screening_Julia", "shared_folder", "data", "bat_metadata",
                            paste0("bat_metadata_", dataset, "bp_slim.csv"))
    ),

    pathogen_fig_min_prev = 0.05,   # Figure 5B: species positive in >= 5% of screened samples

    # ---- figures -------------------------------------------------------------------
    fig_formats = c("jpg", "pdf", "tiff"),
    tiff_compression = "lzw",      # lossless; old files were uncompressed (25-54 MB each)
    relabund_family_avg_width = 18
  )

  overrides <- list(...)
  for (nm in names(overrides)) cfg[[nm]] <- overrides[[nm]]
  cfg
}
