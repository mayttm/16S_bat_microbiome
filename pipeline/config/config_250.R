# 250 bp dataset. Values reproduce batmicrobiome_working_script_250_20260820.R
# and batmicrobiome_shap_script_250_20260820.R.
config_250 <- function(pipeline_root) {
  make_config(
    dataset = "250",
    pipeline_root = pipeline_root,
    permanova_covariate_perms = 9999,
    run_lmm = FALSE,                    # LMM / elimination intentionally 160-only
    relabund_family_avg_width = 14,
    lobocv_label_offset_all = 0.125,
    lobocv_label_offset_multi = -0.06
  )
}
