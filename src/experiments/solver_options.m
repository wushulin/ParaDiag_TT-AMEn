function options = solver_options(caseSpec,cfg,startClock)
%SOLVER_OPTIONS Maps case parameters to common outer and Step-(b) backend options.
% eta_target is the raw block-residual acceptance threshold; backend tolerances control only candidate accuracy.

options.outer_tol = cfg.outer_tol;
options.outer_maxit = cfg.outer_maxit_fgmres;
if strcmp(caseSpec.outer_solver,'richardson')
    options.outer_maxit = cfg.outer_maxit_richardson;
end
options.show_progress = cfg.show_progress;
options.deadline_seconds = cfg.max_case_seconds;
options.start_clock = startClock;
options.adaptive_q_target = NaN;
if isfield(caseSpec,'adaptive_q_target')
    options.adaptive_q_target = caseSpec.adaptive_q_target;
end

pre.block_tol = caseSpec.eta_target;
pre.capture_block_solutions = false;
pre.show_progress = cfg.show_block_progress;
pre.deadline_seconds = cfg.max_case_seconds;
pre.start_clock = startClock;
pre.tt = cfg.tt;
pre.tt.amen_tol = max(cfg.tt.amen_tol_floor, ...
    caseSpec.eta_target*cfg.tt.amen_target_ratios);
pre.classical = cfg.classical;
pre.iterative = cfg.iterative;
if isfield(caseSpec,'ilu_droptol') && isfinite(caseSpec.ilu_droptol)
    pre.iterative.ilu_droptol=caseSpec.ilu_droptol;
end
pre.diagnostics = cfg.diagnostics;
options.preconditioner = pre;
end
