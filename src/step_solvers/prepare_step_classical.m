function state = prepare_step_classical(problem,solverName,options)
%PREPARE_STEP_CLASSICAL Prepare budget-limited lazy sparse-LU caching.
if ~strcmp(solverName,'sparse_direct')
    error('CODE3:UnsupportedStepSolver','Unsupported classical Step-(b) solver.');
end
limits=options.classical;
state=base_state(problem,solverName,limits);
budget=factor_cache_budget(limits);
state.available_memory_bytes=budget.available_memory_bytes;
state.admissible_single_factor_bytes=budget.admissible_single_factor_bytes;
state.admissible_cache_bytes=budget.admissible_cache_bytes;
try
    % Estimate LU factor storage from the first shifted matrix.
    Aprobe=shifted_matrix(problem,1);
    state.resource_estimator='lu_symbfact';
    state.symbolic_factor_entries=estimate_lu_entries(Aprobe);
    % Default model: 32 bytes per nonzero, with a 50% storage margin.
    state.estimated_single_factor_entries= ...
        limits.lu_symbolic_fill_safety*state.symbolic_factor_entries;
    state.estimated_single_factor_bytes= ...
        limits.sparse_complex_bytes_per_entry*state.estimated_single_factor_entries;
    state.estimated_cache_bytes=problem.Nt*state.estimated_single_factor_bytes;
catch ME
    state=fail(state,['setup_failed:' safe_identifier(ME.identifier)]); return;
end
% Skip LU if estimated storage exceeds the single-factor memory limit
% (default: 25% of the batch memory budget; reported as RS).
if state.estimated_single_factor_bytes>state.admissible_single_factor_bytes
    state=fail(state,'resource_skipped:single_factor_memory_estimate'); return;
end
if state.admissible_cache_bytes>=state.estimated_single_factor_bytes
    state.factor_policy='partial_lazy_cache';
else
    state.factor_policy='streamed';
end
state.success=true; state.reason='ok'; state.failure_reason='';
end

function state=base_state(problem,solverName,limits)
state=struct('solver',solverName,'success',false,'reason','','failure_reason','', ...
    'operator_diagnostics',empty_operator_diagnostics(),'factor_policy','streamed', ...
    'resource_estimator','','symbolic_factor_entries',NaN, ...
    'estimated_single_factor_entries',NaN,'estimated_single_factor_bytes',NaN, ...
    'estimated_cache_bytes',NaN,'available_memory_bytes',NaN, ...
    'admissible_single_factor_bytes',NaN,'admissible_cache_bytes',NaN, ...
    'actual_peak_factor_entries',0,'actual_peak_factor_bytes',0, ...
    'actual_persistent_factor_entries',0,'actual_persistent_factor_bytes',0, ...
    'cached_factor_count',0,'persistent_storage_entries',0, ...
    'persistent_storage_bytes',0,'factors',{cell(problem.Nt,1)}, ...
    'factor_storage_entries',zeros(problem.Nt,1), ...
    'factor_storage_bytes',zeros(problem.Nt,1),'classical',limits);
end

function state=fail(state,reason)
state.reason=reason; state.failure_reason=reason;
end

function A=shifted_matrix(problem,n)
A=problem.time.a(n)*speye(problem.Ns)+problem.time.b(n)*problem.H;
end

function count=estimate_lu_entries(A)
try
    % Estimate the combined nonzeros in L and U from the sparsity pattern
    % for the memory precheck.
    count=2*sum(symbfact(spones(A)));
catch
    % If symbfact fails, use ten times the matrix nonzeros as a fallback estimate.
    count=10*nnz(A);
end
count=max(double(count),double(nnz(A)));
end

function id=safe_identifier(id)
if isempty(id), id='unknown'; end
end

function d=empty_operator_diagnostics()
d=struct('compressed_rank',NaN,'mask_rank',NaN,'uncompressed_rank',NaN, ...
    'compression_mode','not_applicable','rounding_relative_tolerance',NaN, ...
    'embedding_sigma',NaN,'compressed_storage',0, ...
    'relative_frobenius_error',NaN,'hermitian_defect',NaN, ...
    'pd_margin_lower_bound',NaN, ...
    'restriction_identity_relative_frobenius_error',NaN, ...
    'restriction_action_relative_error',NaN);
end
