# 160 bp dataset. Values reproduce batmicrobiome_working_script_160_20260820.R
# and batmicrobiome_shap_script_160_20260820.R.
config_160 <- function(pipeline_root) {
  make_config(
    dataset = "160",
    pipeline_root = pipeline_root,
    permanova_covariate_perms = 9999,   # old 160 script used 999; final run 9999 (M, 2026-12-01)
    run_lmm = TRUE,
    relabund_family_avg_width = 18
  )
}
