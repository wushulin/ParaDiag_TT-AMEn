function cfg = paper_settings(profile)
%PAPER_SETTINGS Define experiment grids, solver tolerances, and resource limits.

arguments
    profile (1,:) char {mustBeMember(profile,{'selftest','pilot','paper'})} = 'paper'
end

cfg.profile = profile;
cfg.random_seed = 20260823;
cfg.random_seeds = [20260823,20260824,20260825];
cfg.comparison_random_seeds = 20260823:20260825;
cfg.warmup_random_seed = 20260822;
cfg.tt_toolbox_root = '';
% Section 2, Example 2.1: one independent basic-wave timing/TT diagnostic.
% Kept separate from the E1/E2/E3 performance registry and its cache policy.
cfg.example_2_1 = struct('grid',[31,32],'selftest_grid',[5,6], ...
    'alpha',3e-3,'step_solver','sparse_backslash','tt_svd_tolerance',1e-5, ...
    'applications','all','threads',8);
% Fixed alpha values for the E1, E2, and E3 performance comparisons.
cfg.performance_alpha = struct( ...
    'E1_regular_constant',1e-2, ...
    'E2_lprism_impulse',3e-3, ...
    'E3_variable_medium',3e-3);
cfg.alpha_delta = 0.3;
cfg.mu_target = 0.4;

% The outer iteration stops at a true all-at-once relative residual of 1e-6.
cfg.outer_tol = 1e-6;
cfg.outer_maxit_fgmres = 30;
cfg.outer_maxit_richardson = 100;
cfg.max_case_seconds = 2*60*60;
cfg.show_progress = true;
cfg.show_block_progress = false;
% Generate diagnostic plots outside timed solver calls.

% Relative residual threshold for original block systems.
cfg.eta_base = 1e-5;
cfg.eta_scan = [1e-2,1e-3,1e-4,1e-5,1e-6,1e-7];
cfg.alpha_scan_labels = {'a0p1','a0p01','ath','a1em6'};

% TT-AMEn stage tolerances are [5,1,0.2] times the block residual threshold.
cfg.tt.rhs_tol = 1e-12;
cfg.tt.amen_target_ratios = [5,1,0.2];
cfg.tt.amen_tol_floor = 1e-13;
cfg.tt.nswp = [20,40,60];
cfg.tt.rmax = [96,160,240];
cfg.tt.kickrank = 4;
cfg.tt.verb = 0;
cfg.tt.use_mex = false;
cfg.tt.symm = false;
cfg.tt.trunc_norm = 'residual';

% Block solvers for the performance comparisons.
cfg.step_solvers.formal = {'ttamen','dst','sparse_direct','sparse_iterative'};
cfg.step_solvers.comparison.E1_regular_constant = ...
    {'ttamen','dst','sparse_direct'};
cfg.step_solvers.comparison.E2_lprism_impulse = ...
    {'ttamen','sparse_direct'};
cfg.step_solvers.comparison.E3_variable_medium = ...
    {'ttamen','sparse_direct','sparse_iterative'};

% Classical baseline settings.
cfg.classical.factor_cache_memory_fraction = 0.50;
cfg.classical.single_factor_memory_fraction = 0.25;
cfg.classical.lu_symbolic_fill_safety = 1.50;
% The sparse-factor precheck includes values, row indices, column pointers,
% and a safety margin; final accounting uses actual MATLAB L/U/P/Q sizes.
cfg.classical.sparse_complex_bytes_per_entry = 32;

% Iterative block backend: complex GMRES with ILUTP. Its internal tolerance
% is stricter than the acceptance threshold; acceptance uses the original-block residual.
cfg.iterative.restart = 30;
cfg.iterative.maxit = 20;
cfg.iterative.relative_tolerance_factor = 0.1;
cfg.iterative.minimum_tolerance = 1e-13;
cfg.iterative.ilu_type = 'ilutp';
cfg.iterative.ilu_droptol = 1e-3;
cfg.iterative.ilu_udiag = 1;
cfg.iterative.single_factor_memory_fraction = 0.25;
cfg.iterative.factor_cache_memory_fraction = 0.50;

% Residual-decomposition diagnostics for block solves.
cfg.diagnostics.residual_decomposition = false;
cfg.diagnostics.mpo_relative_perturbation = 0;

% Each formal configuration uses three independent repetitions. Before timing,
% every active backend has one untimed call on its smallest registered grid.
cfg.comparison.repetitions = 3;
cfg.comparison.long_case_repetitions = 3;
cfg.comparison.warmup_repetitions = 1;
cfg.comparison.warmup_strategy = 'once_per_backend_smallest_registered_grid';
cfg.comparison.pilot_grids.E1_regular_constant = [7,8];
cfg.comparison.pilot_grids.E2_lprism_impulse = [7,8];
cfg.comparison.pilot_grids.E3_variable_medium = [8,8];

% Sufficient-condition threshold for the Güttel--Nyman bound.
cfg.plot.maximum_mu = 0.5;

% Memory reserve and admission limits.
cfg.resource.memory_reserve_gb = 4;
cfg.resource.available_memory_fraction = 0.85;
% Estimate outer-vector storage using six FGMRES directions.
cfg.resource.planning_outer_iterations = 6;
cfg.resource.real_bytes = 8;
cfg.resource.complex_bytes = 16;
cfg.resource.index_bytes = 8;
% freeze_memory_budget records these fields once per batch so all repetitions
% and LU/ILU backends share one fixed byte baseline.
cfg.resource.memory_snapshot_available_bytes = NaN;
cfg.resource.memory_snapshot_max_array_bytes = NaN;
cfg.resource.memory_snapshot_physical_available_bytes = NaN;
cfg.resource.available_memory_override_bytes = NaN;

% Grid sizes for the paper experiments.
cfg.paper.example1_grids = [15,16;31,32;63,64;71,72];
cfg.paper.example1_scan_grid = [63,64];
% The L-shaped cut x=y=1/2 aligns with the grid only for odd interior counts.
cfg.paper.example2_grids = [15,16;31,32;47,48;63,64];
cfg.paper.example3_grids = [16,16;32,32;48,48;64,64];
cfg.paper.receiver_reference_max_N = 32;
cfg.paper.direct_reference_max_N = 32;
% Controlled Q study. Q4 is the E3 medium used in the main grid
% comparison. At one common grid, Q2/Q4/Q8 isolate finite-separation
% complexity while matching the coefficient range on a fixed reference grid.
cfg.paper.medium_cases = {'Q2','Q4','Q8'};
cfg.paper.medium_scan_grid = [48,48];
cfg.paper.medium_methods = {'ttamen','sparse_iterative'};

% E1, E2, and E3 baseline solvers and comparison grids.
cfg.direct.methods.E1_regular_constant = {'ttamen','dst'};
cfg.direct.methods.E2_lprism_impulse = {'ttamen','sparse_direct'};
cfg.direct.methods.E3_variable_medium = {'ttamen','sparse_iterative'};
cfg.direct.grids.E1_regular_constant = cfg.paper.example1_grids;
cfg.direct.grids.E2_lprism_impulse = cfg.paper.example2_grids;
cfg.direct.grids.E3_variable_medium = cfg.paper.example3_grids(1:3,:);

if strcmp(profile,'pilot')
    cfg.outer_maxit_fgmres = 8;
    cfg.outer_maxit_richardson = 8;
    cfg.max_case_seconds = 20*60;
elseif strcmp(profile,'selftest')
    cfg.outer_maxit_fgmres = 5;
    cfg.outer_maxit_richardson = 5;
    cfg.max_case_seconds = 10*60;
    cfg.show_progress = false;
end
end
