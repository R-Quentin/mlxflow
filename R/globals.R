# Column names used by dplyr / ggplot2 (non-standard evaluation) and a few helper columns:
# declared here so that R CMD check does not report them as undefined global variables.
utils::globalVariables(c(
  ".cov_rank", ".luminance", ".param_rank", ".requested_ok", ".rgb", ".row_id", ".scaled",
  ".theoretical_q", ".width", ".xmax", ".xmin", "AIC", "AiPE", "BIC", "BICc", "DV", "N", "OFV",
  "Prediction", "Relationship", "Y_TYPE", "abscissa", "added_cov", "bicc", "bins_middles",
  "bold_col", "censored_label", "coefficient", "col_idx", "color_col", "corr", "cov_label",
  "cov_transformed", "cov_value", "covariate", "covariates", "criterion", "delta_OFV",
  "delta_ofv", "df", "distribution", "empirical_lower", "empirical_median", "empirical_upper",
  "estimate", "eta", "fill_col", "flag", "from", "iPE", "id", "indPred", "indivPred_spline",
  "indivPred_spline_abscissa", "ipred_type", "is_alt", "is_best", "iter", "iteration", "label",
  "line_colour", "method", "model_id", "model_name", "monolix_order", "n_cov", "n_in_col",
  "n_in_iter", "n_rel", "neg_log10_p", "no_variability", "obs_time", "observed", "ofv",
  "p.value", "p.value.sa.", "pPE", "p_bound", "p_value", "param_col", "param_row",
  "param_typical", "parameter", "parent_OFV_correct", "parent_id", "parent_id_correct",
  "parent_n_cov", "pdf", "phase", "popPred", "popPred_spline", "popPred_spline_abscissa",
  "pred_type", "predicted", "project", "rank_in_col", "rank_in_iter", "rel_change", "row_idx",
  "rse_new", "run", "se", "shrinkage", "significant", "statistics", "statistics.sa.", "status",
  "text_colour", "theoretical_lower_piLower_pc", "theoretical_lower_piUpper_pc",
  "theoretical_median_piLower_pc", "theoretical_median_piUpper_pc",
  "theoretical_upper_piLower_pc", "theoretical_upper_piUpper_pc", "to", "true_parent_id",
  "type", "typical", "uid", "value", "value_1", "value_2", "value_available", "x", "x_pos",
  "ymax", "ymin"
))
