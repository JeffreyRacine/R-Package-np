#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

/* Routine registration for the npRmpi shared library. */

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
extern SEXP C_np_pltest_angle_columns(SEXP, SEXP);
extern SEXP C_np_indextest_score(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_worker_native_identity(void);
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
extern SEXP C_np_nomad_condition_raise(SEXP);
extern SEXP C_np_ordered_rly_matrix(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_ordered_rly_predict_matrix(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_copula_density_se(SEXP);
extern SEXP C_np_ann_geometry(SEXP, SEXP);
extern SEXP C_np_ann_variance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_ann_variance_faces(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_nomad_r_callback_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_dim_basis(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_nomad_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_projection(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_variance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_conditional_count_levels(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_prepare(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_eval(SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_eval_raw(SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_fixed_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_density_conditional_prepared_destroy(void);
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
extern SEXP C_np_progress_fit_begin(SEXP);
extern SEXP C_np_progress_fit_end(void);
extern SEXP C_np_quantile_conditional(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_prepared_prepare(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_prepared_eval(SEXP, SEXP);
extern SEXP C_np_regression_prepared_eval_raw(SEXP, SEXP);
extern SEXP C_np_regression_prepared_native_search(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_prepared_clear(void);
extern SEXP C_np_lsqregression_bw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_lsqregression_bw_eval(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_regression_conditional_literal(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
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
extern SEXP C_np_progress_signal(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_np_mpi_interrupt_state(SEXP);
extern SEXP C_np_mpi_interrupt_scope(SEXP);
extern SEXP C_np_reset_native_estimator_state(void);
extern SEXP C_np_set_seed(SEXP);
extern SEXP C_np_set_local_regression_mode(SEXP);
extern SEXP C_np_set_active_comm(SEXP, SEXP);
extern SEXP C_np_release_static_buffers(void);
extern SEXP C_np_mpi_init(void);
extern SEXP mpidist(void);
extern SEXP mkstr(SEXP);
extern SEXP mpi_initialize(void);
extern SEXP mpi_runtime_state(void);
extern SEXP mpi_finalize(void);
extern SEXP mpi_get_version(void);
extern SEXP mpi_get_processor_name(void);
extern SEXP mpi_universe_size(void);
extern SEXP mpi_any_source(void);
extern SEXP mpi_any_tag(void);
extern SEXP mpi_undefined(void);
extern SEXP mpi_proc_null(void);
extern SEXP mpi_info_create(SEXP);
extern SEXP mpi_info_set(SEXP, SEXP, SEXP);
extern SEXP mpi_info_get(SEXP, SEXP, SEXP);
extern SEXP mpi_info_free(SEXP);
extern SEXP mpi_realloc_comm(SEXP);
extern SEXP mpi_comm_maxsize(void);
extern SEXP mpi_realloc_status(SEXP);
extern SEXP mpi_status_maxsize(void);
extern SEXP mpi_realloc_request(SEXP);
extern SEXP mpi_request_maxsize(void);
extern SEXP mpi_realloc_datatype(SEXP);
extern SEXP mpi_gather(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_gatherv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_scatter(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_scatterv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_allgather(SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_allgatherv(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_bcast(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_send(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_recv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_reduce(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_allreduce(SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_iprobe(SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_probe(SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_get_count(SEXP, SEXP);
extern SEXP mpi_get_sourcetag(SEXP);
extern SEXP mpi_barrier(SEXP);
extern SEXP mpi_comm_is_null(SEXP);
extern SEXP mpi_comm_size(SEXP);
extern SEXP mpi_comm_rank(SEXP);
extern SEXP mpi_comm_dup(SEXP, SEXP);
extern SEXP mpi_comm_split(SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_comm_c2f(SEXP);
extern SEXP mpi_comm_free(SEXP);
extern SEXP mpi_abort(SEXP);
extern SEXP np_profile_job_register(void);
extern SEXP np_profile_job_abort(void);
extern SEXP mpi_comm_set_errhandler(SEXP);
extern SEXP mpi_comm_test_inter(SEXP);
#ifdef MPI2
extern SEXP mpi_comm_spawn(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
#endif
extern SEXP mpi_comm_get_parent(SEXP);
extern SEXP mpi_is_master(void);
extern SEXP mpi_comm_disconnect(SEXP);
extern SEXP mpi_intercomm_merge(SEXP, SEXP, SEXP);
extern SEXP mpi_comm_remote_size(SEXP);
extern SEXP mpi_sendrecv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_sendrecv_replace(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_cart_create(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_dims_create(SEXP, SEXP, SEXP);
extern SEXP mpi_cartdim_get(SEXP);
extern SEXP mpi_cart_get(SEXP, SEXP);
extern SEXP mpi_cart_rank(SEXP, SEXP);
extern SEXP mpi_cart_coords(SEXP, SEXP, SEXP);
extern SEXP mpi_cart_shift(SEXP, SEXP, SEXP);
extern SEXP mpi_isend(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_irecv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP mpi_wait(SEXP, SEXP);
extern SEXP mpi_test(SEXP, SEXP);
extern SEXP mpi_cancel(SEXP);
extern SEXP mpi_test_cancelled(SEXP);
extern SEXP mpi_waitany(SEXP, SEXP);
extern SEXP mpi_testany(SEXP, SEXP);
extern SEXP mpi_waitall(SEXP);
extern SEXP mpi_testall(SEXP);
extern SEXP mpi_testsome(SEXP);
extern SEXP mpi_waitsome(SEXP);

extern SEXP np_mpi_fanout_begin(SEXP, SEXP);
extern SEXP np_mpi_fanout_send(SEXP, SEXP, SEXP);
extern SEXP np_mpi_fanout_poll(SEXP);
extern SEXP np_mpi_fanout_finish(SEXP);
extern SEXP np_mpi_fanout_owner(SEXP);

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

extern SEXP C_np_plot_udens_d8_column(SEXP, SEXP, SEXP, SEXP, SEXP);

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
  {"C_np_pltest_angle_columns", (DL_FUNC) &C_np_pltest_angle_columns, 2},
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
    {"C_np_worker_native_identity", (DL_FUNC) &C_np_worker_native_identity, 0},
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
    {"np_mpi_fanout_begin", (DL_FUNC) &np_mpi_fanout_begin, 2},
    {"np_mpi_fanout_send", (DL_FUNC) &np_mpi_fanout_send, 3},
    {"np_mpi_fanout_poll", (DL_FUNC) &np_mpi_fanout_poll, 1},
    {"np_mpi_fanout_finish", (DL_FUNC) &np_mpi_fanout_finish, 1},
    {"np_mpi_fanout_owner", (DL_FUNC) &np_mpi_fanout_owner, 1},
    {"C_np_nomad_r_callback_native_search",(DL_FUNC) &C_np_nomad_r_callback_native_search,11},
    {"C_np_dim_basis",                 (DL_FUNC) &C_np_dim_basis,                  6},
    {"C_np_density",                   (DL_FUNC) &C_np_density,                   17},
    {"C_np_density_bw",                (DL_FUNC) &C_np_density_bw,                13},
    {"C_np_density_bw_eval",           (DL_FUNC) &C_np_density_bw_eval,           13},
    {"C_np_density_nomad_native_search",(DL_FUNC) &C_np_density_nomad_native_search,20},
    {"C_np_density_conditional",       (DL_FUNC) &C_np_density_conditional,       35},
    {"C_np_density_conditional_projection",       (DL_FUNC) &C_np_density_conditional_projection,       36},
    {"C_np_density_conditional_variance",(DL_FUNC) &C_np_density_conditional_variance,35},
    {"C_np_conditional_count_levels",  (DL_FUNC) &C_np_conditional_count_levels,  22},
    {"C_np_density_conditional_bw",    (DL_FUNC) &C_np_density_conditional_bw,    22},
    {"C_np_density_conditional_bw_eval",(DL_FUNC) &C_np_density_conditional_bw_eval,22},
    {"C_np_density_conditional_prepared_prepare",(DL_FUNC) &C_np_density_conditional_prepared_prepare,21},
    {"C_np_density_conditional_prepared_eval",(DL_FUNC) &C_np_density_conditional_prepared_eval,2},
    {"C_np_density_conditional_prepared_eval_raw",(DL_FUNC) &C_np_density_conditional_prepared_eval_raw,2},
    {"C_np_density_conditional_prepared_native_search",(DL_FUNC) &C_np_density_conditional_prepared_native_search,12},
    {"C_np_density_conditional_prepared_fixed_native_search",(DL_FUNC) &C_np_density_conditional_prepared_fixed_native_search,12},
    {"C_np_density_conditional_prepared_destroy",(DL_FUNC) &C_np_density_conditional_prepared_destroy,0},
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
    {"C_np_mpi_interrupt_state",       (DL_FUNC) &C_np_mpi_interrupt_state,        1},
    {"C_np_mpi_interrupt_scope",       (DL_FUNC) &C_np_mpi_interrupt_scope,        1},
    {"C_np_quantile_conditional",      (DL_FUNC) &C_np_quantile_conditional,      19},
    {"C_np_regression_bw",             (DL_FUNC) &C_np_regression_bw,             17},
    {"C_np_regression_bw_eval",        (DL_FUNC) &C_np_regression_bw_eval,        17},
    {"C_np_regression_prepared_prepare",(DL_FUNC) &C_np_regression_prepared_prepare,17},
    {"C_np_regression_prepared_eval",(DL_FUNC) &C_np_regression_prepared_eval,2},
    {"C_np_regression_prepared_eval_raw",(DL_FUNC) &C_np_regression_prepared_eval_raw,2},
    {"C_np_regression_prepared_native_search",(DL_FUNC) &C_np_regression_prepared_native_search,11},
    {"C_np_regression_prepared_clear",(DL_FUNC) &C_np_regression_prepared_clear,0},
    {"C_np_lsqregression_bw",          (DL_FUNC) &C_np_lsqregression_bw,          21},
    {"C_np_lsqregression_bw_eval",     (DL_FUNC) &C_np_lsqregression_bw_eval,     21},
    {"C_np_regression",                (DL_FUNC) &C_np_regression,                24},
    {"C_np_regression_conditional_literal",                (DL_FUNC) &C_np_regression_conditional_literal,                24},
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
    {"C_np_set_seed",                  (DL_FUNC) &C_np_set_seed,                   1},
    {"C_np_reset_native_estimator_state",(DL_FUNC) &C_np_reset_native_estimator_state,0},
    {"C_np_set_local_regression_mode", (DL_FUNC) &C_np_set_local_regression_mode,  1},
    {"C_np_set_active_comm",           (DL_FUNC) &C_np_set_active_comm,            2},
    {"C_np_release_static_buffers",    (DL_FUNC) &C_np_release_static_buffers,     0},
    {"C_np_mpi_init",                  (DL_FUNC) &C_np_mpi_init,                   0},
    {"mpidist",                       (DL_FUNC) &mpidist,                         0},
    {"mkstr",                         (DL_FUNC) &mkstr,                           1},
    {"mpi_initialize",                (DL_FUNC) &mpi_initialize,                  0},
    {"mpi_runtime_state",             (DL_FUNC) &mpi_runtime_state,               0},
    {"mpi_finalize",                  (DL_FUNC) &mpi_finalize,                    0},
    {"mpi_get_version",               (DL_FUNC) &mpi_get_version,                 0},
    {"mpi_get_processor_name",        (DL_FUNC) &mpi_get_processor_name,          0},
    {"mpi_universe_size",             (DL_FUNC) &mpi_universe_size,               0},
    {"mpi_any_source",                (DL_FUNC) &mpi_any_source,                  0},
    {"mpi_any_tag",                   (DL_FUNC) &mpi_any_tag,                     0},
    {"mpi_undefined",                 (DL_FUNC) &mpi_undefined,                   0},
    {"mpi_proc_null",                 (DL_FUNC) &mpi_proc_null,                   0},
    {"mpi_info_create",               (DL_FUNC) &mpi_info_create,                 1},
    {"mpi_info_set",                  (DL_FUNC) &mpi_info_set,                    3},
    {"mpi_info_get",                  (DL_FUNC) &mpi_info_get,                    3},
    {"mpi_info_free",                 (DL_FUNC) &mpi_info_free,                   1},
    {"mpi_realloc_comm",              (DL_FUNC) &mpi_realloc_comm,                1},
    {"mpi_comm_maxsize",              (DL_FUNC) &mpi_comm_maxsize,                0},
    {"mpi_realloc_status",            (DL_FUNC) &mpi_realloc_status,              1},
    {"mpi_status_maxsize",            (DL_FUNC) &mpi_status_maxsize,              0},
    {"mpi_realloc_request",           (DL_FUNC) &mpi_realloc_request,             1},
    {"mpi_request_maxsize",           (DL_FUNC) &mpi_request_maxsize,             0},
    {"mpi_realloc_datatype",          (DL_FUNC) &mpi_realloc_datatype,            1},
    {"mpi_gather",                    (DL_FUNC) &mpi_gather,                      5},
    {"mpi_gatherv",                   (DL_FUNC) &mpi_gatherv,                     6},
    {"mpi_scatter",                   (DL_FUNC) &mpi_scatter,                     5},
    {"mpi_scatterv",                  (DL_FUNC) &mpi_scatterv,                    6},
    {"mpi_allgather",                 (DL_FUNC) &mpi_allgather,                   4},
    {"mpi_allgatherv",                (DL_FUNC) &mpi_allgatherv,                  5},
    {"mpi_bcast",                     (DL_FUNC) &mpi_bcast,                       5},
    {"mpi_send",                      (DL_FUNC) &mpi_send,                        5},
    {"mpi_recv",                      (DL_FUNC) &mpi_recv,                        6},
    {"mpi_reduce",                    (DL_FUNC) &mpi_reduce,                      5},
    {"mpi_allreduce",                 (DL_FUNC) &mpi_allreduce,                   4},
    {"mpi_iprobe",                    (DL_FUNC) &mpi_iprobe,                      4},
    {"mpi_probe",                     (DL_FUNC) &mpi_probe,                       4},
    {"mpi_get_count",                 (DL_FUNC) &mpi_get_count,                   2},
    {"mpi_get_sourcetag",             (DL_FUNC) &mpi_get_sourcetag,               1},
    {"mpi_barrier",                   (DL_FUNC) &mpi_barrier,                     1},
    {"mpi_comm_is_null",              (DL_FUNC) &mpi_comm_is_null,                1},
    {"mpi_comm_size",                 (DL_FUNC) &mpi_comm_size,                   1},
    {"mpi_comm_rank",                 (DL_FUNC) &mpi_comm_rank,                   1},
    {"mpi_comm_dup",                  (DL_FUNC) &mpi_comm_dup,                    2},
    {"mpi_comm_split",                (DL_FUNC) &mpi_comm_split,                  4},
    {"mpi_comm_c2f",                  (DL_FUNC) &mpi_comm_c2f,                    1},
    {"mpi_comm_free",                 (DL_FUNC) &mpi_comm_free,                   1},
    {"np_profile_job_register",       (DL_FUNC) &np_profile_job_register,          0},
    {"np_profile_job_abort",          (DL_FUNC) &np_profile_job_abort,             0},
    {"mpi_abort",                     (DL_FUNC) &mpi_abort,                       1},
    {"mpi_comm_set_errhandler",       (DL_FUNC) &mpi_comm_set_errhandler,         1},
    {"mpi_comm_test_inter",           (DL_FUNC) &mpi_comm_test_inter,             1},
#ifdef MPI2
    {"mpi_comm_spawn",                (DL_FUNC) &mpi_comm_spawn,                  7},
#endif
    {"mpi_comm_get_parent",           (DL_FUNC) &mpi_comm_get_parent,             1},
    {"mpi_is_master",                 (DL_FUNC) &mpi_is_master,                   0},
    {"mpi_comm_disconnect",           (DL_FUNC) &mpi_comm_disconnect,             1},
    {"mpi_intercomm_merge",           (DL_FUNC) &mpi_intercomm_merge,             3},
    {"mpi_comm_remote_size",          (DL_FUNC) &mpi_comm_remote_size,            1},
    {"mpi_sendrecv",                  (DL_FUNC) &mpi_sendrecv,                   10},
    {"mpi_sendrecv_replace",          (DL_FUNC) &mpi_sendrecv_replace,            8},
    {"mpi_cart_create",               (DL_FUNC) &mpi_cart_create,                 5},
    {"mpi_dims_create",               (DL_FUNC) &mpi_dims_create,                 3},
    {"mpi_cartdim_get",               (DL_FUNC) &mpi_cartdim_get,                 1},
    {"mpi_cart_get",                  (DL_FUNC) &mpi_cart_get,                    2},
    {"mpi_cart_rank",                 (DL_FUNC) &mpi_cart_rank,                   2},
    {"mpi_cart_coords",               (DL_FUNC) &mpi_cart_coords,                 3},
    {"mpi_cart_shift",                (DL_FUNC) &mpi_cart_shift,                  3},
    {"mpi_isend",                     (DL_FUNC) &mpi_isend,                       6},
    {"mpi_irecv",                     (DL_FUNC) &mpi_irecv,                       6},
    {"mpi_wait",                      (DL_FUNC) &mpi_wait,                        2},
    {"mpi_test",                      (DL_FUNC) &mpi_test,                        2},
    {"mpi_cancel",                    (DL_FUNC) &mpi_cancel,                      1},
    {"mpi_test_cancelled",            (DL_FUNC) &mpi_test_cancelled,              1},
    {"mpi_waitany",                   (DL_FUNC) &mpi_waitany,                     2},
    {"mpi_testany",                   (DL_FUNC) &mpi_testany,                     2},
    {"mpi_waitall",                   (DL_FUNC) &mpi_waitall,                     1},
    {"mpi_testall",                   (DL_FUNC) &mpi_testall,                     1},
    {"mpi_testsome",                  (DL_FUNC) &mpi_testsome,                    1},
    {"mpi_waitsome",                  (DL_FUNC) &mpi_waitsome,                    1},
    {NULL, NULL, 0}
};

void R_init_npRmpi(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
