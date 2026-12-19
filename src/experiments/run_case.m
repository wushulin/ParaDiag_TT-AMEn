function caseResult = run_case(c,cfg)
%RUN_CASE Build and solve one experiment case and collect its results.
% Record residuals, observables, solver statistics, and storage estimates.

resource = check_resources(c,cfg);
caseResult = empty_result(c,resource,cfg);
memoryBefore = memory_snapshot();
if ~resource.passed
    caseResult.summary.status = "resource_skipped";
    caseResult.summary.failure_reason = string(resource.reason);
    caseResult.completed = true;
    return;
end

caseClock = tic;
problem = make_problem(c,cfg);
rhsData = build_rhs(problem);
options = solver_options(c,cfg,caseClock);
[state,setupMeta] = prepare_step_solver(problem,c.step_solver,options.preconditioner);
caseResult.setup = setupMeta;
caseResult.operator = operator_summary(problem,state);
caseResult.summary = copy_operator_metadata(caseResult.summary,caseResult.operator);
caseResult.summary = copy_setup_resources(caseResult.summary,setupMeta);
caseResult.summary.factor_policy = string(setupMeta.factor_policy);
if ~state.success
    if startsWith(state.reason,'resource_skipped')
        caseResult.summary.status = "resource_skipped";
    else
        caseResult.summary.status = "setup_failed";
    end
    caseResult.summary.failure_reason = string(state.reason);
    caseResult.setup = setupMeta;
    caseResult.summary.operator_storage_bytes = matlab_variable_bytes(problem.H);
    caseResult.summary.accounted_storage_bytes = caseResult.summary.operator_storage_bytes;
    caseResult.completed = true;
    return;
end

solveClock = tic;
if strcmp(c.outer_solver,'richardson')
    result = tt_richardson(problem,rhsData.b,state,options);
else
    result = right_fgmres(problem,rhsData.b,state,options);
end
solveTime = toc(solveClock);
if isfield(result,'state'), state=result.state; end
setupMeta=refresh_setup_resources(setupMeta,state);
caseResult.setup=setupMeta;
caseResult.summary=copy_setup_resources(caseResult.summary,setupMeta);
caseResult.summary.factor_policy=string(state.factor_policy);

sequential = [];
if strcmp(c.outer_solver,'fgmres') && ~rhsData.has_exact_solution && ...
        c.N <= cfg.paper.receiver_reference_max_N
    sequential = sequential_leapfrog_reference(problem,rhsData);
end
caseResult.observables = extract_observables(problem,result.solution,sequential);
if isfield(c,'store_solution') && c.store_solution
    caseResult.solution = result.solution;
end
caseResult.history = result.history;
caseResult.block_history = result.block_history;
caseResult.summary = summarize_case(caseResult.summary,c,problem,state,rhsData, ...
    result,solveTime,caseResult.observables);
caseResult.summary.observed_memory_delta_bytes = memory_snapshot()-memoryBefore;
caseResult.summary = storage_accounting(caseResult.summary,caseResult,state,problem,c);
caseResult.completed = true;
end

function out = empty_result(c,r,cfg)
alphaRange = alpha_bound_interval(c.Nt,c.eta_target,cfg.mu_target);
alphaFeasible = alphaRange.feasible && c.alpha >= alphaRange.lower && ...
    c.alpha <= alphaRange.upper;
s = struct('run_id',string(cfg.run_id),'source_run_id',string(cfg.run_id), ...
    'case_id',string(c.id), ...
    'problem_kind',string(c.problem_kind), ...
    'analysis_group',string(c.analysis_group),'N',c.N,'Nt',c.Nt, ...
    'active_spatial_dof',r.active_spatial_dof,'background_spatial_dof',r.background_spatial_dof, ...
    'N_tensor',r.background_spatial_dof,'N_system',r.all_at_once_unknowns, ...
    'all_at_once_unknowns',r.all_at_once_unknowns, ...
    'N_all_at_once',r.all_at_once_unknowns,'alpha',c.alpha, ...
    'alpha_delta_candidate',field_or(c,'alpha_delta_candidate',NaN), ...
    'alpha_label',string(c.alpha_label),'outer_solver',string(c.outer_solver), ...
    'step_solver',string(c.step_solver),'suite',"",'repeat_id',NaN, ...
    'ilu_droptol',field_or(c,'ilu_droptol',NaN), ...
    'medium_case',string(field_or(c,'medium_case','not_applicable')), ...
    'medium_separation_terms',field_or(c,'medium_separation_terms',NaN), ...
    'medium_inclusion_count',field_or(c,'medium_inclusion_count',NaN), ...
    'coefficient_min',NaN,'coefficient_max',NaN, ...
    'coefficient_reference_min',NaN,'coefficient_reference_max',NaN, ...
    'outer_tolerance',cfg.outer_tol,'eta_target',c.eta_target,'eta_bound_limit',c.eta_bound_limit, ...
    'chi_upper',c.chi_upper,'kappa_V',c.kappa_V, ...
    'bound_budget_valid',c.bound_budget_valid, ...
    'alpha_bound_interval_exists',alphaRange.feasible, ...
    'alpha_bound_feasible',alphaFeasible,'status',"not_run", ...
    'failure_reason',"",'outer_iterations',0,'final_true_relative_residual',NaN, ...
    'pde_error_Linf_L2h',NaN,'pde_error',NaN, ...
    'receiver_relative_error',NaN,'receiver_error',NaN, ...
    'max_eta_blk',NaN,'median_eta_blk',NaN, ...
    'max_true_block_residual',NaN,'mu_column_max',NaN,'mu_star',NaN, ...
    'max_defect_bound_qhat',NaN,'max_mu_over_qhat',NaN, ...
    'fgmres_defect_bound_holds',false,'outer_bound_holds',false, ...
    'fgmres_defect_bound_status',"not_evaluated", ...
    'outer_bound_status',"not_evaluated", ...
    'bound_failure_reason',"", ...
    'richardson_actual_factor_max',NaN,'richardson_bound_factor_max',NaN, ...
    'accepted_min_tt_rank',NaN,'accepted_max_tt_rank',NaN, ...
    'accepted_median_tt_rank',NaN,'accepted_p90_tt_rank',NaN, ...
    'tt_rank_ge_half_fraction',NaN,'tt_rank_full_fraction',NaN, ...
    'peak_trial_tt_rank',NaN, ...
    'mpo_rank',NaN,'total_sweeps',NaN,'retry_rate',NaN,'highest_resource_blocks',NaN, ...
    'backend_iterations',NaN,'factor_build_count',NaN, ...
    'factor_setup_time_seconds',NaN,'krylov_time_seconds',NaN, ...
    'candidate_solve_time_seconds',NaN,'diagnostic_time_seconds',NaN, ...
    'factor_storage_entries',NaN, ...
    'gmres_nonzero_flag_fraction',NaN,'gmres_flag_max',NaN, ...
    'setup_time_seconds',NaN,'transform_time_seconds',NaN,'step_b_time_seconds',NaN, ...
    'residual_check_time_seconds',NaN, ...
    'outer_overhead_seconds',NaN,'total_time_seconds',NaN, ...
        'block_compression_factor',NaN, ... % Minimum block compression factor
    'block_compression_bg_min',NaN,'block_compression_bg_median',NaN, ...
    'block_compression_bg_max',NaN,'block_compression_active_min',NaN, ...
    'block_compression_active_median',NaN,'block_compression_active_max',NaN, ...
    'application_compression_bg_min',NaN,'application_compression_bg_median',NaN, ...
    'application_compression_bg_max',NaN,'application_compression_active_min',NaN, ...
    'application_compression_active_median',NaN,'application_compression_active_max',NaN, ...
    'tt_application_storage_peak_entries',NaN, ...
    'tt_application_storage_p90_entries',NaN, ...
    'tt_application_storage_median_entries',NaN, ...
    'tt_application_storage_peak_bytes',NaN, ...
    'tt_application_storage_p90_bytes',NaN, ...
    'tt_application_storage_median_bytes',NaN, ...
    'accepted_level_1_rate',NaN,'accepted_level_2_rate',NaN, ...
    'accepted_level_3_rate',NaN, ...
    'accepted_tt_storage_entries',NaN, ...
    'full_block_entries',r.background_spatial_dof,'estimated_peak_bytes',r.estimated_peak_bytes, ...
    'operator_storage_bytes',NaN,'krylov_storage_peak_bytes',NaN, ...
    'transform_workspace_peak_bytes',NaN,'solver_transient_peak_bytes',NaN, ...
    'factor_storage_peak_bytes',NaN,'factor_storage_persistent_bytes',NaN, ...
    'preconditioner_persistent_bytes',NaN,'outer_persistent_peak_bytes',NaN, ...
    'transform_additional_peak_bytes',NaN, ...
    'step_b_block_workspace_peak_bytes',NaN, ...
    'step_b_additional_peak_bytes',NaN, ...
    'tt_block_core_peak_bytes',NaN,'tt_block_core_volume_bytes',NaN, ...
    'modeled_peak_memory_bytes',NaN, ...
    'accounted_storage_bytes',NaN,'observed_memory_delta_bytes',NaN, ...
    'resource_estimator',"",'symbolic_factor_entries',NaN, ...
    'estimated_single_factor_entries',NaN,'estimated_single_factor_bytes',NaN, ...
    'estimated_cache_bytes',NaN,'available_memory_bytes',NaN, ...
    'admissible_single_factor_bytes',NaN,'admissible_cache_bytes',NaN, ...
    'actual_peak_factor_entries',NaN,'actual_peak_factor_bytes',NaN, ...
    'actual_persistent_factor_entries',NaN,'actual_persistent_factor_bytes',NaN, ...
    'cached_factor_count',NaN, ...
    'factor_policy',"not_applicable", ...
    'hardware_id',string(hardware_id()), ...
    'suite_config_hash',string(scientific_config_hash(cfg)), ...
    'case_run_hash',"",'config_hash',"",'planned_repetitions',NaN);
out = struct('case_spec',c,'resource',r,'setup',struct(),'summary',s,'operator',struct(), ...
    'history',table(),'block_history',table(), ...
    'observables',struct(),'solution',[],'completed',false);
end

function s = summarize_case(s,c,problem,state,rhsData,result,solveTime,obs)
s.status = normalize_status(result.status);
if any(strcmp(result.status,{'converged','happy_breakdown','initial_residual_zero','exact_zero_residual'}))
    s.failure_reason = "";
else
    s.failure_reason = string(result.status);
end
s.outer_iterations = result.iterations;
s.final_true_relative_residual = result.relative_residual;
s.setup_time_seconds = state.setup_time;
s.factor_policy = string(state.factor_policy);
s.total_time_seconds = state.setup_time+solveTime;

if rhsData.has_exact_solution
    U = reshape(real(result.solution-rhsData.exact_solution),problem.Ns,problem.Nt);
    s.pde_error_Linf_L2h = problem.h^(3/2)*max(vecnorm(U,2,1));
    s.pde_error = s.pde_error_Linf_L2h;
end

if isfield(obs,'receiver_relative_error')
    s.receiver_relative_error = obs.receiver_relative_error;
    s.receiver_error = s.receiver_relative_error;
end

h = result.history; b = result.block_history;
if ~isempty(h)
    s.max_eta_blk = max(h.eta_blk,[],'omitnan');
    s.median_eta_blk = median(h.eta_blk,'omitnan');
    s.max_true_block_residual = max(h.max_true_block_residual,[],'omitnan');
    s.transform_time_seconds = sum(h.transform_time,'omitnan');
    s.step_b_time_seconds = sum(h.step_solve_time,'omitnan');
    s.candidate_solve_time_seconds = sum(h.candidate_solve_time,'omitnan');
    s.factor_setup_time_seconds = sum(h.factor_setup_time,'omitnan');
    s.krylov_time_seconds = sum(h.krylov_time,'omitnan');
    s.diagnostic_time_seconds = sum(h.diagnostic_time,'omitnan');
    s.factor_build_count = sum(h.factor_build_count,'omitnan');
    s.residual_check_time_seconds = sum(h.residual_check_time,'omitnan');
    s.outer_overhead_seconds = max(0,solveTime-sum(h.preconditioner_time,'omitnan'));
    if strcmp(c.outer_solver,'fgmres')
        s.mu_column_max = max(h.mu_column,[],'omitnan');
        s.mu_star = s.mu_column_max;
        s.max_defect_bound_qhat = max(h.defect_bound_qhat,[],'omitnan');
        ratio = h.mu_column./h.defect_bound_qhat;
        ratio = ratio(isfinite(ratio));
        if ~isempty(ratio), s.max_mu_over_qhat = max(ratio); end
        s.fgmres_defect_bound_holds = all(h.defect_bound_holds);
        s.outer_bound_holds = s.fgmres_defect_bound_holds;
        statuses=string(h.defect_bound_status);
        if any(statuses=="observed_violation")
            s.fgmres_defect_bound_status="observed_violation";
        elseif any(statuses=="condition_invalid")
            s.fgmres_defect_bound_status="condition_invalid";
        elseif ~isempty(statuses) && all(statuses=="verified")
            s.fgmres_defect_bound_status="verified";
        else
            s.fgmres_defect_bound_status="not_evaluated";
        end
        s.outer_bound_status=s.fgmres_defect_bound_status;
        failures = unique(string(h.bound_failure_reason(h.bound_failure_reason~="")),'stable');
        if ~isempty(failures), s.bound_failure_reason = join(failures," | "); end
    else
        s.outer_bound_holds = all(h.qhat_bound<1) && ...
            all(h.theta <= h.qhat_bound.*(1+1e-10));
        statuses=string(h.defect_bound_status);
        if any(statuses=="observed_violation")
            s.outer_bound_status="observed_violation";
        elseif any(statuses=="condition_invalid")
            s.outer_bound_status="condition_invalid";
        elseif ~isempty(statuses) && all(statuses=="verified")
            s.outer_bound_status="verified";
        else
            s.outer_bound_status="not_evaluated";
        end
        s.richardson_actual_factor_max=max(h.theta,[],'omitnan');
        s.richardson_bound_factor_max=max(h.qhat_bound,[],'omitnan');
    end
end
if ~isempty(b)
    accepted = b.success & isfinite(b.accepted_rank);
    if any(accepted)
        tt=tt_block_statistics(b,problem.N,problem.N_tensor,problem.N_active);
        s.accepted_min_tt_rank = tt.rank_min;
        s.accepted_max_tt_rank = tt.rank_max;
        s.accepted_median_tt_rank = tt.rank_median;
        s.accepted_p90_tt_rank = tt.rank_p90;
        s.tt_rank_ge_half_fraction = tt.rank_ge_half_fraction;
        s.tt_rank_full_fraction = tt.rank_full_fraction;
        s.accepted_tt_storage_entries = max(b.accepted_solution_storage(accepted));
        storage = b.accepted_solution_storage(accepted);
        cBg = problem.N_tensor./storage;
        cActive = problem.N_active./storage;
        s.block_compression_bg_min = min(cBg);
        s.block_compression_bg_median = median(cBg);
        s.block_compression_bg_max = max(cBg);
        s.block_compression_active_min = min(cActive);
        s.block_compression_active_median = median(cActive);
        s.block_compression_active_max = max(cActive);
        s.block_compression_factor = s.block_compression_bg_min;

        s.tt_application_storage_peak_entries=tt.application_storage_peak_entries;
        s.tt_application_storage_p90_entries=tt.application_storage_p90_entries;
        s.tt_application_storage_median_entries=tt.application_storage_median_entries;
        s.tt_application_storage_peak_bytes=tt.application_storage_peak_bytes;
        s.tt_application_storage_p90_bytes=tt.application_storage_p90_bytes;
        s.tt_application_storage_median_bytes=tt.application_storage_median_bytes;
        s.application_compression_bg_min = tt.application_compression_bg(1);
        s.application_compression_bg_median = tt.application_compression_bg(2);
        s.application_compression_bg_max = tt.application_compression_bg(3);
        s.application_compression_active_min = tt.application_compression_active(1);
        s.application_compression_active_median = tt.application_compression_active(2);
        s.application_compression_active_max = tt.application_compression_active(3);

        levels = b.accepted_resource_level(accepted);
        for level = 1:3
            s.(sprintf('accepted_level_%d_rate',level)) = nnz(levels==level)/numel(levels);
        end
    end
    s.peak_trial_tt_rank = max(b.peak_trial_rank,[],'omitnan');
    s.total_sweeps = sum(b.sweeps,'omitnan');
    s.retry_rate = nnz(b.retries>0)/height(b);
    s.highest_resource_blocks = nnz(b.retries>=b.resource_levels-1 & isfinite(b.resource_levels));
    finiteIterations=b.backend_iterations(isfinite(b.backend_iterations));
    if ~isempty(finiteIterations), s.backend_iterations=sum(finiteIterations); end
    finiteFlags=b.gmres_flag(isfinite(b.gmres_flag));
    if ~isempty(finiteFlags)
        s.gmres_nonzero_flag_fraction=nnz(finiteFlags~=0)/numel(finiteFlags);
        s.gmres_flag_max=max(finiteFlags);
    end
    s.factor_storage_entries = max(b.factor_storage_entries,[],'omitnan');
    factorBytes=b.factor_storage_bytes(isfinite(b.factor_storage_bytes));
    if ~isempty(factorBytes)
        s.actual_peak_factor_bytes=max(factorBytes);
        factorEntries=b.factor_storage_entries(isfinite(b.factor_storage_entries));
        if ~isempty(factorEntries), s.actual_peak_factor_entries=max(factorEntries); end
    end
end
s.mpo_rank = state.operator_diagnostics.compressed_rank;
end

function status=normalize_status(raw)
if any(strcmp(raw,{'converged','happy_breakdown','initial_residual_zero','exact_zero_residual'}))
    status="converged";
elseif startsWith(raw,'invalid_inner:case_time_limit')
    status="time_limit";
elseif startsWith(raw,'invalid_inner:')
    status="inner_residual_failed";
elseif strcmp(raw,'maximum_iterations') || strcmp(raw,'arnoldi_breakdown')
    status="outer_not_converged";
else
    status=string(raw);
end
end

function bytes=memory_snapshot()
bytes=NaN;
try
    info=memory; bytes=double(info.MemUsedMATLAB);
catch
end
end

function s=storage_accounting(s,caseResult,state,problem,c)
% Count each persistent object once. problem.H is the original sparse
% certificate operator; TT/MPO data or cached factors live in state.
operatorBytes=matlab_variable_bytes(problem.H);
preconditionerPersistent=state.persistent_storage_bytes;
krylovEntries=history_max(caseResult.history,'krylov_storage',NaN);
if isfinite(krylovEntries)
    krylovBytes=16*krylovEntries;
else
    if strcmp(c.outer_solver,'richardson')
        krylovBytes=16*4*caseResult.resource.all_at_once_unknowns;
    else
        krylovBytes=0;
    end
end
transformAdditional=history_max(caseResult.history, ...
    'transform_additional_peak_bytes',0);
stepBBlock=history_max(caseResult.history, ...
    'step_b_block_workspace_peak_bytes',0);
stepBAdditional=history_max(caseResult.history, ...
    'step_b_additional_peak_bytes',0);
ttCorePeak=history_max(caseResult.history,'tt_block_core_peak_bytes',0);
ttCoreVolume=history_max(caseResult.history,'tt_block_core_volume_bytes',0);
outerPersistent=operatorBytes+preconditionerPersistent+krylovBytes;
modeledPeak=outerPersistent+max(transformAdditional,stepBAdditional);
s.operator_storage_bytes=operatorBytes;
s.krylov_storage_peak_bytes=krylovBytes;
s.preconditioner_persistent_bytes=preconditionerPersistent;
s.outer_persistent_peak_bytes=outerPersistent;
s.transform_additional_peak_bytes=transformAdditional;
s.step_b_block_workspace_peak_bytes=stepBBlock;
s.step_b_additional_peak_bytes=stepBAdditional;
s.tt_block_core_peak_bytes=ttCorePeak;
s.tt_block_core_volume_bytes=ttCoreVolume;
s.modeled_peak_memory_bytes=modeledPeak;
s.transform_workspace_peak_bytes=transformAdditional;
s.solver_transient_peak_bytes=stepBAdditional;
s.factor_storage_peak_bytes=history_max(caseResult.history, ...
    'factor_storage_peak_bytes',field_or(state,'actual_peak_factor_bytes',0));
s.factor_storage_persistent_bytes=field_or(state, ...
    'actual_persistent_factor_bytes',0);
s.accounted_storage_bytes=modeledPeak; % Estimated total storage in bytes
end

function s=copy_setup_resources(s,meta)
names={'resource_estimator','symbolic_factor_entries', ...
    'estimated_single_factor_entries','estimated_single_factor_bytes', ...
    'estimated_cache_bytes','available_memory_bytes', ...
    'admissible_single_factor_bytes','admissible_cache_bytes', ...
    'actual_peak_factor_entries','actual_peak_factor_bytes', ...
    'actual_persistent_factor_entries','actual_persistent_factor_bytes', ...
    'cached_factor_count'};
for k=1:numel(names)
    if isfield(meta,names{k})
        if strcmp(names{k},'resource_estimator')
            if isempty(meta.(names{k}))
                s.(names{k})="";
            else
                s.(names{k})=string(meta.(names{k}));
            end
        else
            s.(names{k})=meta.(names{k});
        end
    end
end
end

function meta=refresh_setup_resources(meta,state)
names={'factor_policy','persistent_storage_entries','persistent_storage_bytes', ...
    'actual_peak_factor_entries','actual_peak_factor_bytes', ...
    'actual_persistent_factor_entries','actual_persistent_factor_bytes', ...
    'cached_factor_count'};
for k=1:numel(names)
    if isfield(state,names{k}), meta.(names{k})=state.(names{k}); end
end
end

function value=history_max(history,name,fallback)
value=fallback;
if isempty(history) || ~ismember(name,history.Properties.VariableNames), return; end
x=history.(name); x=x(isfinite(x));
if ~isempty(x), value=max(x); end
end

function value=field_or(s,name,fallback)
if isfield(s,name), value=s.(name); else, value=fallback; end
end

function s=copy_operator_metadata(s,op)
s.medium_case=string(field_or(op,'medium_case',s.medium_case));
s.medium_separation_terms=field_or(op,'coefficient_separation_terms', ...
    s.medium_separation_terms);
s.medium_inclusion_count=field_or(op,'medium_inclusion_count', ...
    s.medium_inclusion_count);
s.coefficient_min=field_or(op,'coefficient_min',NaN);
s.coefficient_max=field_or(op,'coefficient_max',NaN);
s.coefficient_reference_min=field_or(op,'coefficient_reference_min',NaN);
s.coefficient_reference_max=field_or(op,'coefficient_reference_max',NaN);
end

function op = operator_summary(problem,state)
d = state.operator_diagnostics;
op = struct('problem_kind',string(problem.kind),'active_dof',problem.Ns, ...
    'background_dof',prod(problem.modes), ...
    'spatial_mpo_rank',field_or(d,'compressed_rank',NaN), ...
    'mask_mpo_rank',field_or(d,'mask_rank',NaN), ...
    'uncompressed_spatial_mpo_rank',field_or(d,'uncompressed_rank',NaN), ...
    'mpo_construction_mode',string(field_or(d,'compression_mode','not_applicable')), ...
    'mpo_rounding_relative_tolerance', ...
        field_or(d,'rounding_relative_tolerance',NaN), ...
    'embedding_sigma',field_or(d,'embedding_sigma',NaN), ...
    'spatial_mpo_storage_entries',field_or(d,'compressed_storage',0), ...
    'mpo_relative_frobenius_error',field_or(d,'relative_frobenius_error',NaN), ...
    'mpo_hermitian_defect',field_or(d,'hermitian_defect',NaN), ...
    'pd_margin_lower_bound',field_or(d,'pd_margin_lower_bound',NaN), ...
    'restriction_identity_relative_frobenius_error', ...
        field_or(d,'restriction_identity_relative_frobenius_error',NaN), ...
    'restriction_action_relative_error', ...
        field_or(d,'restriction_action_relative_error',NaN), ...
    'coefficient_min',NaN,'coefficient_max',NaN, ...
    'coefficient_reference_min',NaN,'coefficient_reference_max',NaN, ...
    'coefficient_separation_terms',NaN,'cut_coordinate',NaN, ...
    'medium_case',"not_applicable",'medium_inclusion_count',NaN, ...
    'lshape_discrete_equivalence_error',NaN);
if isfield(problem,'coefficient_min')
    op.coefficient_min = problem.coefficient_min;
    op.coefficient_max = problem.coefficient_max;
    op.coefficient_reference_min=field_or(problem,'coefficient_reference_min',NaN);
    op.coefficient_reference_max=field_or(problem,'coefficient_reference_max',NaN);
end
if isfield(problem,'coefficient_separation_terms')
    op.coefficient_separation_terms=problem.coefficient_separation_terms;
end
if isfield(problem,'medium_case')
    op.medium_case=string(problem.medium_case);
    op.medium_inclusion_count=problem.medium_inclusion_count;
end
if isfield(problem,'cut_coordinate')
    op.cut_coordinate=problem.cut_coordinate;
    op.lshape_discrete_equivalence_error=problem.lshape_discrete_equivalence_error;
end
end
