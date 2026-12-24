#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

/* Routine registration for the serial np shared library. */

/* .Call calls */
extern SEXP C_npbin_grid(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_npbin_adjacent(SEXP, SEXP);
extern SEXP C_npbin_concentration(SEXP);
extern SEXP C_npbin_runs(SEXP);
extern SEXP C_np_sigtest_residual_block(SEXP, SEXP, SEXP);
extern SEXP C_np_sigtest_contrast_block(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_pljoint_powell(SEXP, SEXP, SEXP);
extern SEXP C_np_pltest_angles(SEXP);
extern SEXP C_np_pltest_prefix_scores(SEXP, SEXP, SEXP);
extern SEXP C_np_indextest_score(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_fgd_evaluate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_rule(SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_axis(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_hull(SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_refits(SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_normalizer(SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_joint_refits(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_joint_block(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_joint_moments(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_series_means(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_joint_covariance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_compact_q2_moments(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_compact_q2_covariance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_beta_factor(SEXP);
extern SEXP C_np_plot_udens_beta_region_objective(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_d8_column(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_nomad_condition_raise(SEXP);
extern SEXP C_np_ordered_rly_matrix(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_ordered_rly_predict_matrix(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_copula_density_se(SEXP);
extern SEXP C_np_ann_geometry(SEXP, SEXP);
extern SEXP C_np_ann_variance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_ann_variance_faces(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_dim_basis(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_nomad_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_prepare(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_eval(SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_eval_raw(SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_fixed_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_destroy(void);
extern SEXP C_np_density_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_projection(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_variance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_conditional_count_levels(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_lp_apply_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_pljoint_cell_sums(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_lp_apply_conditional_ctx(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_lp_apply_conditional_ctx_literal(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_lp_sigtest_conditional_ctx(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lc_hat_normalize(SEXP, SEXP);
extern SEXP C_np_lp_batch_project(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lp_batch_project_ranked(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lp_adjoint_prepared(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lp_adjoint_prepared_ridge(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lp_support_rank(SEXP, SEXP, SEXP);
extern SEXP C_np_lp_design_identity(SEXP);
extern SEXP C_np_lp_design_support_rank(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_reghat_lp_matrix_fast(SEXP, SEXP, SEXP);
extern SEXP C_np_conditional_lp_pair_se(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_reghat_lp_matrix_norm(SEXP, SEXP, SEXP);
extern SEXP C_np_reghat_lp_matrix_external(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_reghat_row_norm(SEXP);
extern SEXP C_np_npscoef_batch_zero_solve(SEXP, SEXP);
extern SEXP C_np_npscoef_plot_solve(SEXP, SEXP);
extern SEXP C_np_npscoef_batch_project(SEXP, SEXP);
extern SEXP C_np_entropy_gaussian_integrand(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_entropy_symmetric_summation_counts(SEXP, SEXP, SEXP);
extern SEXP C_np_entropy_bivariate_summation(SEXP, SEXP, SEXP);
extern SEXP C_np_entropy_bivariate_summation_rows(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_entropy_bivariate_summation_xindex(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_entropy_univariate_summation_counts(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_categorical_profile_kernel_tile(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_nomad_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_conditional_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_conditional_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_distribution_conditional_nomad_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_kernelsum(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_kernelsum_conditional_literal(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_k1_geometry_validate(SEXP, SEXP, SEXP);
extern SEXP C_np_kernelsum_power12(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_quantile_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_nomad_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_nomad_r_callback_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lsqregression_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lsqregression_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_conditional_literal(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_progress_signal(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_progress_fit_begin(SEXP);
extern SEXP C_np_progress_fit_end(void);
extern SEXP C_np_reset_native_estimator_state(void);
extern SEXP C_np_set_seed(SEXP);
extern SEXP C_np_release_static_buffers(void);

extern SEXP C_np_profile_likelihood(SEXP);
extern SEXP C_np_exact_profiles(SEXP, SEXP);
extern SEXP C_np_regression_global_groups(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_batch_statistics(SEXP, SEXP);
extern SEXP C_np_plot_alllarge_derivative(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_gate_dispatch(SEXP, SEXP, SEXP);
extern SEXP C_np_bias_gaussian_extrapolate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_bias_gaussian_center(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_projection_apply(SEXP, SEXP, SEXP);

extern SEXP C_np_plot_regression_gradient_projection(SEXP);
extern SEXP C_np_plot_beta_moment_weights(SEXP);
extern SEXP C_np_plot_lsq_precision_propagate(SEXP, SEXP);
extern SEXP C_np_plot_ann_kernel_terms(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_ann_cdf_terms(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_nn_response_jet(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);

extern SEXP C_np_plot_ann_rank_decode(SEXP, SEXP);

extern SEXP C_np_rng_scope_materialize(void);
extern SEXP C_np_rng_scope_restore_absent(void);

extern SEXP C_np_plot_udens_bb_log_moments(SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_bb_factor(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_bb_guide(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_plot_udens_bb_guide_order(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);

extern SEXP C_np_plot_udens_bb_draw(SEXP, SEXP);

extern SEXP C_np_iv_scores(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

extern SEXP C_np_iv_weight_product(SEXP, SEXP, SEXP, SEXP, SEXP);

extern SEXP C_np_iv_integrate(SEXP, SEXP, SEXP, SEXP);

extern SEXP C_np_iv_tikh_retry(SEXP, SEXP);
extern SEXP C_np_iv_projection(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_iv_case_qr(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_iv_taylor_scores(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_iv_gram_inverses(SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"C_npbin_grid", (DL_FUNC) &C_npbin_grid, 6},
    {"C_npbin_adjacent", (DL_FUNC) &C_npbin_adjacent, 2},
    {"C_npbin_concentration", (DL_FUNC) &C_npbin_concentration, 1},
    {"C_npbin_runs", (DL_FUNC) &C_npbin_runs, 1},
    {"C_np_iv_tikh_retry", (DL_FUNC) &C_np_iv_tikh_retry, 2},
    {"C_np_iv_projection", (DL_FUNC) &C_np_iv_projection, 7},
    {"C_np_iv_case_qr", (DL_FUNC) &C_np_iv_case_qr, 4},
    {"C_np_iv_taylor_scores", (DL_FUNC) &C_np_iv_taylor_scores, 6},
    {"C_np_iv_gram_inverses", (DL_FUNC) &C_np_iv_gram_inverses, 2},
    {"C_np_iv_integrate", (DL_FUNC) &C_np_iv_integrate, 4},
    {"C_np_iv_weight_product", (DL_FUNC) &C_np_iv_weight_product, 5},
    {"C_np_iv_scores", (DL_FUNC) &C_np_iv_scores, 12},
  {"C_np_pltest_prefix_scores", (DL_FUNC) &C_np_pltest_prefix_scores, 3},
  {"C_np_sigtest_residual_block", (DL_FUNC) &C_np_sigtest_residual_block, 3},
  {"C_np_sigtest_contrast_block", (DL_FUNC) &C_np_sigtest_contrast_block, 5},
    {"C_np_pljoint_powell", (DL_FUNC) &C_np_pljoint_powell, 3},
  {"C_np_pltest_angles", (DL_FUNC) &C_np_pltest_angles, 1},
    {"C_np_indextest_score", (DL_FUNC) &C_np_indextest_score, 5},
    {"C_np_plot_udens_bb_draw", (DL_FUNC) &C_np_plot_udens_bb_draw, 2},
  {"C_np_plot_udens_bb_log_moments", (DL_FUNC) &C_np_plot_udens_bb_log_moments, 3},
  {"C_np_plot_udens_bb_factor", (DL_FUNC) &C_np_plot_udens_bb_factor, 6},
  {"C_np_plot_udens_bb_guide", (DL_FUNC) &C_np_plot_udens_bb_guide, 6},
    {"C_np_plot_udens_bb_guide_order", (DL_FUNC) &C_np_plot_udens_bb_guide_order, 7},
    {"C_np_rng_scope_materialize", (DL_FUNC) &C_np_rng_scope_materialize, 0},
    {"C_np_rng_scope_restore_absent", (DL_FUNC) &C_np_rng_scope_restore_absent, 0},
    {"C_np_plot_fgd_evaluate", (DL_FUNC) &C_np_plot_fgd_evaluate, 5},
    {"C_np_plot_udens_beta_rule", (DL_FUNC) &C_np_plot_udens_beta_rule, 2},
    {"C_np_plot_udens_beta_axis", (DL_FUNC) &C_np_plot_udens_beta_axis, 5},
    {"C_np_plot_udens_beta_hull", (DL_FUNC) &C_np_plot_udens_beta_hull, 3},
    {"C_np_plot_udens_beta_refits", (DL_FUNC) &C_np_plot_udens_beta_refits, 2},
    {"C_np_plot_udens_beta_normalizer", (DL_FUNC) &C_np_plot_udens_beta_normalizer, 2},
    {"C_np_plot_udens_beta_joint_refits", (DL_FUNC) &C_np_plot_udens_beta_joint_refits, 5},
    {"C_np_plot_udens_beta_joint_block", (DL_FUNC) &C_np_plot_udens_beta_joint_block, 4},
    {"C_np_plot_udens_beta_joint_moments", (DL_FUNC) &C_np_plot_udens_beta_joint_moments, 6},
    {"C_np_plot_udens_beta_series_means", (DL_FUNC) &C_np_plot_udens_beta_series_means, 6},
    {"C_np_plot_udens_beta_joint_covariance", (DL_FUNC) &C_np_plot_udens_beta_joint_covariance, 8},
    {"C_np_plot_udens_compact_q2_moments", (DL_FUNC) &C_np_plot_udens_compact_q2_moments, 6},
    {"C_np_plot_udens_compact_q2_covariance", (DL_FUNC) &C_np_plot_udens_compact_q2_covariance, 8},
    {"C_np_plot_udens_beta_factor", (DL_FUNC) &C_np_plot_udens_beta_factor, 1},
    {"C_np_plot_udens_beta_region_objective", (DL_FUNC) &C_np_plot_udens_beta_region_objective, 5},
    {"C_np_plot_udens_d8_column", (DL_FUNC) &C_np_plot_udens_d8_column, 5},
    {"C_np_plot_ann_rank_decode", (DL_FUNC) &C_np_plot_ann_rank_decode, 2},
    {"C_np_plot_regression_gradient_projection", (DL_FUNC) &C_np_plot_regression_gradient_projection, 1},
    {"C_np_plot_beta_moment_weights", (DL_FUNC) &C_np_plot_beta_moment_weights, 1},
    {"C_np_plot_lsq_precision_propagate", (DL_FUNC) &C_np_plot_lsq_precision_propagate, 2},
    {"C_np_plot_ann_kernel_terms", (DL_FUNC) &C_np_plot_ann_kernel_terms, 6},
    {"C_np_plot_ann_cdf_terms", (DL_FUNC) &C_np_plot_ann_cdf_terms, 6},
    {"C_np_plot_nn_response_jet", (DL_FUNC) &C_np_plot_nn_response_jet, 7},
    {"C_np_profile_likelihood", (DL_FUNC) &C_np_profile_likelihood, 1},
    {"C_np_exact_profiles", (DL_FUNC) &C_np_exact_profiles, 2},
    {"C_np_regression_global_groups", (DL_FUNC) &C_np_regression_global_groups, 4},
    {"C_np_regression_batch_statistics", (DL_FUNC) &C_np_regression_batch_statistics, 2},
    {"C_np_plot_alllarge_derivative", (DL_FUNC) &C_np_plot_alllarge_derivative, 10},
    {"C_np_plot_gate_dispatch", (DL_FUNC) &C_np_plot_gate_dispatch, 3},
    {"C_np_bias_gaussian_extrapolate", (DL_FUNC) &C_np_bias_gaussian_extrapolate, 5},
    {"C_np_bias_gaussian_center", (DL_FUNC) &C_np_bias_gaussian_center, 5},
    {"C_np_plot_projection_apply", (DL_FUNC) &C_np_plot_projection_apply, 3},
    {"C_np_nomad_condition_raise", (DL_FUNC) &C_np_nomad_condition_raise, 1},
    {"C_np_ordered_rly_matrix", (DL_FUNC) &C_np_ordered_rly_matrix, 4},
    {"C_np_ordered_rly_predict_matrix", (DL_FUNC) &C_np_ordered_rly_predict_matrix, 4},
    {"C_np_dim_basis",                 (DL_FUNC) &C_np_dim_basis,                  6},
    {"C_np_density",                   (DL_FUNC) &C_np_density,                   17},
    {"C_np_density_bw",                (DL_FUNC) &C_np_density_bw,                13},
    {"C_np_density_bw_eval",           (DL_FUNC) &C_np_density_bw_eval,           13},
    {"C_np_density_nomad_native_search",(DL_FUNC) &C_np_density_nomad_native_search,20},
    {"C_np_density_conditional_prepared_prepare",(DL_FUNC) &C_np_density_conditional_prepared_prepare,21},
    {"C_np_density_conditional_prepared_eval",(DL_FUNC) &C_np_density_conditional_prepared_eval,2},
    {"C_np_density_conditional_prepared_eval_raw",(DL_FUNC) &C_np_density_conditional_prepared_eval_raw,2},
    {"C_np_density_conditional_prepared_native_search",(DL_FUNC) &C_np_density_conditional_prepared_native_search,12},
    {"C_np_density_conditional_prepared_fixed_native_search",(DL_FUNC) &C_np_density_conditional_prepared_fixed_native_search,12},
    {"C_np_density_conditional_prepared_destroy",(DL_FUNC) &C_np_density_conditional_prepared_destroy,0},
    {"C_np_density_conditional",       (DL_FUNC) &C_np_density_conditional,       35},
    {"C_np_density_conditional_projection",       (DL_FUNC) &C_np_density_conditional_projection,       36},
    {"C_np_density_conditional_variance",(DL_FUNC) &C_np_density_conditional_variance,35},
    {"C_np_conditional_count_levels",  (DL_FUNC) &C_np_conditional_count_levels,  22},
    {"C_np_regression_lp_apply_conditional",(DL_FUNC) &C_np_regression_lp_apply_conditional,24},
    {"C_np_pljoint_cell_sums", (DL_FUNC) &C_np_pljoint_cell_sums, 6},
    {"C_np_regression_lp_apply_conditional_ctx",(DL_FUNC) &C_np_regression_lp_apply_conditional_ctx,27},
    {"C_np_regression_lp_apply_conditional_ctx_literal",(DL_FUNC) &C_np_regression_lp_apply_conditional_ctx_literal,27},
    {"C_np_regression_lp_sigtest_conditional_ctx",(DL_FUNC) &C_np_regression_lp_sigtest_conditional_ctx,32},
    {"C_np_lc_hat_normalize",             (DL_FUNC) &C_np_lc_hat_normalize,              2},
    {"C_np_lp_batch_project",             (DL_FUNC) &C_np_lp_batch_project,              5},
    {"C_np_lp_batch_project_ranked", (DL_FUNC) &C_np_lp_batch_project_ranked, 6},
    {"C_np_lp_adjoint_prepared", (DL_FUNC) &C_np_lp_adjoint_prepared, 4},
    {"C_np_lp_adjoint_prepared_ridge", (DL_FUNC) &C_np_lp_adjoint_prepared_ridge, 4},
    {"C_np_lp_support_rank", (DL_FUNC) &C_np_lp_support_rank, 3},
    {"C_np_lp_design_identity", (DL_FUNC) &C_np_lp_design_identity, 1},
    {"C_np_lp_design_support_rank", (DL_FUNC) &C_np_lp_design_support_rank, 4},
    {"C_np_reghat_lp_matrix_fast",       (DL_FUNC) &C_np_reghat_lp_matrix_fast,        3},
    {"C_np_conditional_lp_pair_se",      (DL_FUNC) &C_np_conditional_lp_pair_se,       5},
    {"C_np_reghat_lp_matrix_norm",       (DL_FUNC) &C_np_reghat_lp_matrix_norm,        3},
    {"C_np_reghat_lp_matrix_external",   (DL_FUNC) &C_np_reghat_lp_matrix_external,    4},
    {"C_np_reghat_row_norm",             (DL_FUNC) &C_np_reghat_row_norm,              1},
    {"C_np_npscoef_batch_zero_solve",    (DL_FUNC) &C_np_npscoef_batch_zero_solve,     2},
    {"C_np_npscoef_plot_solve",    (DL_FUNC) &C_np_npscoef_plot_solve,     2},
    {"C_np_npscoef_batch_project",       (DL_FUNC) &C_np_npscoef_batch_project,        2},
    {"C_np_entropy_gaussian_integrand",  (DL_FUNC) &C_np_entropy_gaussian_integrand,   4},
    {"C_np_entropy_symmetric_summation_counts",(DL_FUNC) &C_np_entropy_symmetric_summation_counts,3},
    {"C_np_entropy_bivariate_summation",(DL_FUNC) &C_np_entropy_bivariate_summation,3},
    {"C_np_entropy_bivariate_summation_rows",(DL_FUNC) &C_np_entropy_bivariate_summation_rows,4},
    {"C_np_entropy_bivariate_summation_xindex",(DL_FUNC) &C_np_entropy_bivariate_summation_xindex,4},
    {"C_np_entropy_univariate_summation_counts",(DL_FUNC) &C_np_entropy_univariate_summation_counts,4},
    {"C_np_categorical_profile_kernel_tile",(DL_FUNC) &C_np_categorical_profile_kernel_tile,12},
    {"C_np_density_conditional_bw",    (DL_FUNC) &C_np_density_conditional_bw,    22},
    {"C_np_density_conditional_bw_eval",(DL_FUNC) &C_np_density_conditional_bw_eval,22},
    {"C_np_distribution_bw",           (DL_FUNC) &C_np_distribution_bw,            16},
    {"C_np_distribution_bw_eval",      (DL_FUNC) &C_np_distribution_bw_eval,       16},
    {"C_np_distribution_nomad_native_search",(DL_FUNC) &C_np_distribution_nomad_native_search, 23},
    {"C_np_distribution_conditional_bw",(DL_FUNC) &C_np_distribution_conditional_bw,25},
    {"C_np_distribution_conditional_bw_eval",(DL_FUNC) &C_np_distribution_conditional_bw_eval,25},
    {"C_np_distribution_conditional_nomad_native_search",(DL_FUNC) &C_np_distribution_conditional_nomad_native_search,32},
    {"C_np_kernelsum",                 (DL_FUNC) &C_np_kernelsum,                 19},
    {"C_np_kernelsum_conditional_literal",                 (DL_FUNC) &C_np_kernelsum_conditional_literal,                 19},
    {"C_np_copula_density_se",          (DL_FUNC) &C_np_copula_density_se,           1},
    {"C_np_ann_geometry",               (DL_FUNC) &C_np_ann_geometry,                2},
    {"C_np_ann_variance",               (DL_FUNC) &C_np_ann_variance,                7},
    {"C_np_ann_variance_faces",         (DL_FUNC) &C_np_ann_variance_faces,          8},
    {"C_np_regression_k1_geometry_validate",(DL_FUNC) &C_np_regression_k1_geometry_validate,3},
    {"C_np_kernelsum_power12",         (DL_FUNC) &C_np_kernelsum_power12,         19},
    {"C_np_progress_fit_begin",        (DL_FUNC) &C_np_progress_fit_begin,         1},
    {"C_np_progress_fit_end",          (DL_FUNC) &C_np_progress_fit_end,           0},
    {"C_np_progress_signal",           (DL_FUNC) &C_np_progress_signal,            4},
    {"C_np_reset_native_estimator_state",(DL_FUNC) &C_np_reset_native_estimator_state,0},
    {"C_np_quantile_conditional",      (DL_FUNC) &C_np_quantile_conditional,      19},
    {"C_np_regression_bw",             (DL_FUNC) &C_np_regression_bw,             17},
    {"C_np_regression_bw_eval",        (DL_FUNC) &C_np_regression_bw_eval,        17},
    {"C_np_regression_nomad_native_search",(DL_FUNC) &C_np_regression_nomad_native_search,25},
    {"C_np_nomad_r_callback_native_search",(DL_FUNC) &C_np_nomad_r_callback_native_search,11},
    {"C_np_lsqregression_bw",          (DL_FUNC) &C_np_lsqregression_bw,          21},
    {"C_np_lsqregression_bw_eval",     (DL_FUNC) &C_np_lsqregression_bw_eval,     21},
    {"C_np_regression",                (DL_FUNC) &C_np_regression,                24},
    {"C_np_regression_conditional_literal",                (DL_FUNC) &C_np_regression_conditional_literal,                24},
    {"C_np_set_seed",                  (DL_FUNC) &C_np_set_seed,                   1},
    {"C_np_release_static_buffers",    (DL_FUNC) &C_np_release_static_buffers,     0},
    {NULL, NULL, 0}
};

void R_init_np(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    /* Serial package uses registered symbols only. */
    R_useDynamicSymbols(dll, FALSE);
}
