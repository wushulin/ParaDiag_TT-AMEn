function [w,meta,state] = solve_step_block(g,n,problem,state,options,rhsScale)
%SOLVE_STEP_BLOCK Solve one spatial block with the selected backend.
tBlock=tic;
switch state.solver
    case 'sparse_backslash'
        [w,meta] = solve_step_backslash(g,n,problem,options,rhsScale);
    case 'ttamen'
        [w,meta] = solve_block_ttamen(g,problem,state,n,options,rhsScale);
        meta.accepted = meta.success;
        meta.amen_sweeps = meta.sweeps;
        meta.operator_storage_entries = meta.shifted_operator_storage;
        meta.shifted_operator_storage_bytes = 16*meta.shifted_operator_storage;
        meta.factor_storage_entries = NaN;
        meta.factor_storage_bytes = 0;
        meta.backend_iterations = NaN;
        meta.gmres_flag = NaN;
        meta.factor_policy = 'not_applicable';
    case 'dst'
        [w,meta] = solve_step_dst(g,n,problem,state,options,rhsScale);
    case 'sparse_direct'
        [w,meta,state] = solve_step_classical(g,n,problem,state,options,rhsScale);
    case 'sparse_iterative'
        [w,meta,state] = solve_step_iterative(g,n,problem,state,options,rhsScale);
    otherwise
        error('CODE3:UnsupportedStepSolver','Unsupported Step-(b) solver: %s.',state.solver);
end
meta.block_total_time=toc(tBlock);
meta=cross_backend_fields(meta);
end

function meta=cross_backend_fields(meta)
defaults=struct('candidate_solve_time',NaN,'factor_setup_time',0, ...
    'krylov_time',0,'triangular_solve_time',0, ...
    'gmres_solution_iteration',NaN,'gmres_outer_iteration',NaN, ...
    'gmres_inner_iteration',NaN,'gmres_work_iterations',NaN, ...
    'gmres_relres',NaN,'gmres_resvec_length',NaN, ...
    'gmres_preconditioned_residual_norm',NaN,'diagnostic_time',0, ...
    'rhs_compression_time',0,'operator_assembly_time',0);
names=fieldnames(defaults);
for k=1:numel(names)
    if ~isfield(meta,names{k}), meta.(names{k})=defaults.(names{k}); end
end
if ~isfinite(meta.candidate_solve_time) && isfield(meta,'solve_time')
    meta.candidate_solve_time=meta.solve_time;
end
end
