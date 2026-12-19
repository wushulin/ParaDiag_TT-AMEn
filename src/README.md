# MATLAB file guide

Each project `.m` file is listed once below. Use the [main README](../README.md) for commands and paper outputs.
The bundled [TT-Toolbox](../external/TT-Toolbox-master/README.md) provides tensor classes and `amen_solve2`.

## Experiment drivers and plots

| File | Purpose |
| --- | --- |
| [run_example_2_1.m](../run_example_2_1.m) | Compute Example 2.1 timings and the block-compression data for Figure 2.1. |
| [run_parameter_study.m](../run_parameter_study.m) | Compute Table 6.1's alpha and tolerance studies; also offers a supplementary ILUTP study. |
| [run_experiments.m](../run_experiments.m) | Run selected E1/E2/E3/Q groups or the Figure 6.1 experiment; also accepts Example 2.1. |
| [run_full_reproduction.m](../run_full_reproduction.m) | Run the algebraic checks and all eight paper experiment groups; save a stage log. |
| [plot_figure_2_1.m](../plot_figure_2_1.m) | Draw Figure 2.1's unfolding singular values and TT ranks from CSVs. |
| [plot_figure_6_1.m](../plot_figure_6_1.m) | Draw Figure 6.1's actual residuals and theoretical bounds from its CSV. |

## Export and run recovery

| File | Purpose |
| --- | --- |
| [build_example_2_1_outputs.m](../build_example_2_1_outputs.m) | Summarize completed Example 2.1 records and export its timing CSV and Figure 2.1. |
| [build_comparison_outputs.m](../build_comparison_outputs.m) | Export Tables 6.2–6.4 from completed comparison records. |
| [build_medium_outputs.m](../build_medium_outputs.m) | Export Table 6.5's two-, four- and eight-term medium comparison. |
| [build_figure_6_1_output.m](../build_figure_6_1_output.m) | Calculate the bound curves from saved histories and export Figure 6.1's CSV and plots. |
| [resume_run.m](../resume_run.m) | Continue an interrupted comparison or residual-bound run from its saved plan. |
| [finish_run.m](../finish_run.m) | Check completed comparison or residual-bound records and export their tables and figures again. |

## Settings and tests

| File | Purpose |
| --- | --- |
| [paper_settings.m](../config/paper_settings.m) | Set grids, tolerances, solver parameters, repetitions and resource limits. |
| [parameter_study_settings.m](../config/parameter_study_settings.m) | Set the parameter values and grids used by the sensitivity studies. |
| [run_quick_checks.m](../run_quick_checks.m) | Run the algebraic checks from the package root. |
| [run_tests.m](../run_tests.m) | Set paths and the random seed, then run and report the algebraic checks. |
| [algebraic_tests.m](../tests/algebraic_tests.m) | Check system assembly, block solvers, residual bounds and experiment settings. |

## Wave problems and discretization — `src/problems/`

| File | Purpose |
| --- | --- |
| [make_problem.m](problems/make_problem.m) | Select and construct E1, E2 or E3. |
| [make_problem_example1.m](problems/make_problem_example1.m) | Construct E1's constant-coefficient cube problem with a known exact solution. |
| [make_problem_example2.m](problems/make_problem_example2.m) | Construct E2's local-impact problem on a three-dimensional L-shaped prism. |
| [make_problem_example3.m](problems/make_problem_example3.m) | Construct E3's heterogeneous wave problem with Q2, Q4 or Q8 coefficient terms. |
| [make_problem_motivation.m](problems/make_problem_motivation.m) | Construct the homogeneous wave problem used in Example 2.1. |
| [build_rhs.m](problems/build_rhs.m) | Assemble the time-discrete right-hand side from forcing and initial data. |
| [build_flux_stiffness_1d.m](problems/build_flux_stiffness_1d.m) | Build the one-dimensional variable-coefficient flux-difference matrix. |
| [kron_sparse_factors.m](problems/kron_sparse_factors.m) | Assemble sparse Kronecker products in the code's spatial vectorization order. |
| [build_time_data.m](problems/build_time_data.m) | Compute the eigenvalues and scaling for alpha-circulant time diagonalization. |
| [time_transform.m](problems/time_transform.m) | Apply the forward or inverse time transform using FFTs and diagonal scaling. |
| [apply_all_at_once.m](problems/apply_all_at_once.m) | Apply the all-at-once operator without assembling its full matrix. |
| [build_explicit_all_at_once.m](problems/build_explicit_all_at_once.m) | Assemble the all-at-once matrix for small algebraic checks. |
| [sequential_leapfrog_reference.m](problems/sequential_leapfrog_reference.m) | Compute a sequential reference using the same time-stepping scheme. |

## ParaDiag and TT-AMEn — `src/preconditioners/`

| File | Purpose |
| --- | --- |
| [apply_preconditioner.m](preconditioners/apply_preconditioner.m) | Transform in time, solve the shifted blocks and transform back. |
| [prepare_preconditioner.m](preconditioners/prepare_preconditioner.m) | Prepare and store the chosen block solver. |
| [build_spatial_mpo.m](preconditioners/build_spatial_mpo.m) | Construct the spatial MPO from the problem's separated matrix terms. |
| [solve_block_ttamen.m](preconditioners/solve_block_ttamen.m) | Solve one shifted block with TT-AMEn, check its residual and retry if needed. |
| [call_amen_solver.m](preconditioners/call_amen_solver.m) | Call `amen_solve2` with the selected tolerance, sweep limit and rank limit. |
| [configure_tt_toolbox.m](preconditioners/configure_tt_toolbox.m) | Find the bundled or user-specified TT-Toolbox and add its paths. |
| [tt_identity_mpo.m](preconditioners/tt_identity_mpo.m) | Construct a rank-one identity MPO. |
| [tt_kron_factors.m](preconditioners/tt_kron_factors.m) | Construct a rank-one MPO from spatial matrix factors. |
| [tt_storage_count.m](preconditioners/tt_storage_count.m) | Count the scalar entries stored in TT or MPO cores. |
| [tt_sweep_count.m](preconditioners/tt_sweep_count.m) | Count completed AMEn sweeps from solver diagnostics. |

## Outer iterations — `src/solvers/`

| File | Purpose |
| --- | --- |
| [right_fgmres.m](solvers/right_fgmres.m) | Run right-preconditioned FGMRES and check the true residual at each iteration. |
| [tt_richardson.m](solvers/tt_richardson.m) | Run preconditioned Richardson iteration and record the residual-product bound. |
| [preconditioner_metrics.m](solvers/preconditioner_metrics.m) | Collect block-solver statistics in each outer-iteration record. |

## Shifted block solvers — `src/step_solvers/`

| File | Purpose |
| --- | --- |
| [prepare_step_solver.m](step_solvers/prepare_step_solver.m) | Prepare the requested block-solver backend. |
| [solve_step_block.m](step_solvers/solve_step_block.m) | Send one shifted block to the selected backend. |
| [prepare_step_ttamen.m](step_solvers/prepare_step_ttamen.m) | Prepare the spatial and identity MPOs for TT-AMEn. |
| [prepare_step_dst.m](step_solvers/prepare_step_dst.m) | Precompute the sine-transform spectrum for E1's constant-coefficient operator. |
| [solve_step_dst.m](step_solvers/solve_step_dst.m) | Solve a shifted block using three-dimensional DST-I. |
| [prepare_step_classical.m](step_solvers/prepare_step_classical.m) | Prepare sparse-LU factor caching within the memory budget. |
| [solve_step_classical.m](step_solvers/solve_step_classical.m) | Solve a shifted block using sparse LU and reuse cached factors. |
| [prepare_step_iterative.m](step_solvers/prepare_step_iterative.m) | Prepare GMRES–ILUTP settings and the ILU factor cache. |
| [solve_step_iterative.m](step_solvers/solve_step_iterative.m) | Solve a shifted block using GMRES with ILUTP. |
| [prepare_step_backslash.m](step_solvers/prepare_step_backslash.m) | Prepare MATLAB sparse backslash for Example 2.1, without factor caching. |
| [solve_step_backslash.m](step_solvers/solve_step_backslash.m) | Solve a shifted block with sparse `A\g`, including a new factorization. |
| [check_original_block.m](step_solvers/check_original_block.m) | Check whether a candidate meets the original shifted-system residual tolerance. |
| [factor_cache_budget.m](step_solvers/factor_cache_budget.m) | Calculate memory limits for one factorization and the total factor cache. |
| [classical_factor_storage.m](step_solvers/classical_factor_storage.m) | Count stored entries and bytes in sparse LU or ILU factors. |
| [gmres_iteration_metadata.m](step_solvers/gmres_iteration_metadata.m) | Record GMRES iteration counts. |

## Residuals, ranks and storage — `src/diagnostics/`

| File | Purpose |
| --- | --- |
| [analyze_block_compressibility.m](diagnostics/analyze_block_compressibility.m) | Compute unfolding spectra, TT ranks, compression errors and storage for Example 2.1. |
| [alpha_bound_interval.m](diagnostics/alpha_bound_interval.m) | Find the alpha interval satisfying a target defect bound. |
| [computable_defect_bound.m](diagnostics/computable_defect_bound.m) | Evaluate the defect bound from the measured block residuals. |
| [residual_budget_for_target.m](diagnostics/residual_budget_for_target.m) | Calculate a sufficient block-residual tolerance for a target defect bound. |
| [tt_block_statistics.m](diagnostics/tt_block_statistics.m) | Summarize accepted TT ranks and solution-core storage per preconditioner application. |
| [deterministic_quantile.m](diagnostics/deterministic_quantile.m) | Calculate an interpolated quantile without Statistics Toolbox. |
| [matlab_variable_bytes.m](diagnostics/matlab_variable_bytes.m) | Read a MATLAB variable's storage size in bytes. |
| [hardware_id.m](diagnostics/hardware_id.m) | Record the processor, MATLAB release and computational thread count. |

## Experiment setup — `src/experiments/`

| File | Purpose |
| --- | --- |
| [build_cases.m](experiments/build_cases.m) | Define solver and residual-bound experiment cases. |
| [build_comparison_cases.m](experiments/build_comparison_cases.m) | Define the block-solver comparison cases and settings. |
| [build_paper_comparison_cases.m](experiments/build_paper_comparison_cases.m) | Select E1/DST, E2/LU and E3/GMRES–ILUTP cases, plus the Richardson diagnostic. |
| [build_example_cases.m](experiments/build_example_cases.m) | Select one E1, E2 or E3 comparison group and its repetition counts. |
| [build_medium_cases.m](experiments/build_medium_cases.m) | Define the fixed-grid Q2/Q4/Q8 comparison for Table 6.5. |
| [build_figure_6_1_cases.m](experiments/build_figure_6_1_cases.m) | Select Richardson and FGMRES cases for Figure 6.1. |
| [build_backend_warmup_plan.m](experiments/build_backend_warmup_plan.m) | Plan one untimed smallest-grid warm-up for each block solver. |
| [run_case.m](experiments/run_case.m) | Construct and solve one case, then collect its residuals, timings and statistics. |
| [run_or_reuse_case.m](experiments/run_or_reuse_case.m) | Compute a case or reuse completed results with matching settings. |
| [solver_options.m](experiments/solver_options.m) | Convert case settings into outer-solver and block-solver options. |
| [performance_alpha_for.m](experiments/performance_alpha_for.m) | Return the practical alpha selected for E1, E2 or E3. |
| [block_residual_budget.m](experiments/block_residual_budget.m) | Calculate the block tolerance allowed by the configured defect target. |
| [check_resources.m](experiments/check_resources.m) | Estimate memory needs before starting a case. |
| [freeze_memory_budget.m](experiments/freeze_memory_budget.m) | Set one memory budget for the batch and its LU/ILU caches. |
| [case_run_hash.m](experiments/case_run_hash.m) | Identify a case, its settings and repeat for result reuse. |
| [alpha_label_token.m](experiments/alpha_label_token.m) | Convert alpha to a stable label for case IDs and filenames. |
| [extract_observables.m](experiments/extract_observables.m) | Extract receiver traces, wave-field slices and coefficient slices. |
| [record_example_2_1_diagnostics.m](experiments/record_example_2_1_diagnostics.m) | Record block solutions in an untimed solve and calculate their compression statistics. |
| [finalize_experiment_outputs.m](experiments/finalize_experiment_outputs.m) | Call the table and figure exporters for the completed experiment group. |

## Result output — `src/output/`

| File | Purpose |
| --- | --- |
| [plot_amen_sweeps.m](output/plot_amen_sweeps.m) | Plot Figures 6.2–6.4 from the selected repeat's block histories. |
| [append_tt_rank_statistics.m](output/append_tt_rank_statistics.m) | Add TT-rank statistics to the exported comparison table. |
| [standardize_block_history.m](output/standardize_block_history.m) | Give block-history records consistent column names across solvers. |
| [summary_structs_to_table.m](output/summary_structs_to_table.m) | Convert run-summary structures into a MATLAB table. |
| [write_comparison_results.m](output/write_comparison_results.m) | Write comparison summaries, per-run results and iteration histories. |
| [write_results.m](output/write_results.m) | Write residual-bound summaries and iteration histories. |
| [write_manifest.m](output/write_manifest.m) | Save the run environment, settings, experiment scope and status. |
| [scientific_config_hash.m](output/scientific_config_hash.m) | Identify shared scientific and solver settings for comparison records. |
