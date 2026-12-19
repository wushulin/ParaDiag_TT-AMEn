function summary=write_comparison_results(runs,cfg)
%WRITE_COMPARISON_RESULTS Writes all examples and methods to a common CSV set.
done=runs([runs.completed]);
if isempty(done), summary=table(); return; end
raw=summary_structs_to_table([done.summary]);
writetable(raw,fullfile(cfg.output_dir,'raw_runs.csv'));

keys=unique(raw.case_id,'stable');
rows=cell(numel(keys),1);
skips=false(numel(keys),1);
for k=1:numel(keys)
    part=raw(raw.case_id==keys(k),:);
    ok=part.status=="converged" | part.status=="happy_breakdown" | ...
        part.status=="initial_residual_zero" | ...
        part.status=="exact_zero_residual";
    row=table(keys(k),'VariableNames',{'case_id'});
    copy={'problem_kind','N','Nt','active_spatial_dof','N_tensor','N_all_at_once', ...
        'alpha','alpha_delta_candidate','eta_target','outer_solver','step_solver', ...
        'ilu_droptol', ...
        'medium_case','medium_separation_terms','medium_inclusion_count', ...
        'coefficient_min','coefficient_max','coefficient_reference_min', ...
        'coefficient_reference_max', ...
        'factor_policy','resource_estimator','hardware_id', ...
        'suite_config_hash'};
    for q=1:numel(copy), row.(copy{q})=part.(copy{q})(1); end
    plans=unique(part.planned_repetitions(isfinite(part.planned_repetitions)));
    if isscalar(plans), row.planned_repetitions=plans;
    else, error('CODE3:RepetitionPlan','Missing or inconsistent plan for %s.',keys(k)); end
    row.completed_repetitions=height(part);
    row.successful_repetitions=nnz(ok);
    row.repetition_plan_complete=height(part)==row.planned_repetitions;
    if ~row.repetition_plan_complete
        row.status="incomplete_repetitions";
    elseif any(~ok) && any(ok)
        row.status="unstable_repetition";
    elseif any(ok)
        row.status="converged";
    else
        row.status=part.status(1);
    end
    reasons=unique(part.failure_reason(part.failure_reason~=""),'stable');
    row.failure_reason=join(reasons," | ");
    row.time_median=safe_stat(part.total_time_seconds(ok),'median');
    row.time_min=safe_stat(part.total_time_seconds(ok),'min');
    row.time_max=safe_stat(part.total_time_seconds(ok),'max');
    row.time_iqr=local_iqr(part.total_time_seconds(ok));
    representative=part([],:);
    if any(ok)
        candidates=find(ok);
        [~,nearest]=min(abs(part.total_time_seconds(ok)-row.time_median));
        representative=part(candidates(nearest),:);
        row.representative_repeat_id=representative.repeat_id;
        row.representative_random_seed=representative.case_random_seed;
        row.representative_run_id=representative.run_id;
        row.representative_source_run_id=representative.source_run_id;
        row.representative_case_run_hash=representative.case_run_hash;
        row.representative_total_time=representative.total_time_seconds;
        row.representative_setup_time=representative.setup_time_seconds;
        row.representative_step_b_time=representative.step_b_time_seconds;
        row.representative_transform_time=representative.transform_time_seconds;
        row.representative_residual_check_time= ...
            representative.residual_check_time_seconds;
        row.representative_outer_overhead_time= ...
            representative.outer_overhead_seconds;
    else
        row.representative_repeat_id=NaN;
        row.representative_random_seed=NaN;
        row.representative_run_id="";
        row.representative_source_run_id="";
        row.representative_case_run_hash="";
        row.representative_total_time=NaN;
        row.representative_setup_time=NaN;
        row.representative_step_b_time=NaN;
        row.representative_transform_time=NaN;
        row.representative_residual_check_time=NaN;
        row.representative_outer_overhead_time=NaN;
    end
    row.step_b_time_median=safe_stat(part.step_b_time_seconds(ok),'median');
    row.step_b_time_min=safe_stat(part.step_b_time_seconds(ok),'min');
    row.step_b_time_max=safe_stat(part.step_b_time_seconds(ok),'max');
    row.step_b_time_fraction=row.step_b_time_median/max(row.time_median,realmin);
    row.candidate_solve_time_median=safe_stat( ...
        part.candidate_solve_time_seconds(ok),'median');
    row.factor_setup_time_median=safe_stat( ...
        part.factor_setup_time_seconds(ok),'median');
    row.krylov_time_median=safe_stat(part.krylov_time_seconds(ok),'median');
    row.factor_build_count_median=safe_stat(part.factor_build_count(ok),'median');
    row.setup_time_median=safe_stat(part.setup_time_seconds(ok),'median');
    row.setup_time_min=safe_stat(part.setup_time_seconds(ok),'min');
    row.setup_time_max=safe_stat(part.setup_time_seconds(ok),'max');
    row.transform_time_median=safe_stat(part.transform_time_seconds(ok),'median');
    row.transform_time_min=safe_stat(part.transform_time_seconds(ok),'min');
    row.transform_time_max=safe_stat(part.transform_time_seconds(ok),'max');
    row.residual_check_time_median=safe_stat(part.residual_check_time_seconds(ok),'median');
    row.residual_check_time_min=safe_stat(part.residual_check_time_seconds(ok),'min');
    row.residual_check_time_max=safe_stat(part.residual_check_time_seconds(ok),'max');
    row.outer_overhead_time_median=safe_stat(part.outer_overhead_seconds(ok),'median');
    row.outer_overhead_time_min=safe_stat(part.outer_overhead_seconds(ok),'min');
    row.outer_overhead_time_max=safe_stat(part.outer_overhead_seconds(ok),'max');
    row.outer_iterations_median=safe_stat(part.outer_iterations(ok),'median');
    row.outer_iterations_min=safe_stat(part.outer_iterations(ok),'min');
    row.outer_iterations_max=safe_stat(part.outer_iterations(ok),'max');
    row.iteration_count_consistent=numel(unique(part.outer_iterations(ok)))<=1;
    row.final_true_relative_residual_min=safe_stat( ...
        part.final_true_relative_residual(ok),'min');
    row.final_true_relative_residual_max=safe_stat( ...
        part.final_true_relative_residual(ok),'max');
    if isempty(representative)
        row.outer_iterations_representative=NaN;
        row.final_true_relative_residual=NaN;
        row.pde_error_Linf_L2h=NaN;
        row.receiver_relative_error=NaN;
        row.accounted_storage_bytes=NaN;
    else
        row.outer_iterations_representative=representative.outer_iterations;
        row.final_true_relative_residual=representative.final_true_relative_residual;
        row.pde_error_Linf_L2h=representative.pde_error_Linf_L2h;
        row.receiver_relative_error=representative.receiver_relative_error;
        row.accounted_storage_bytes=representative.accounted_storage_bytes;
    end
    row.tt_rank_max_over_repetitions= ...
        safe_stat(part.accepted_max_tt_rank(ok),'max');
    row.observed_memory_delta_bytes=safe_stat(part.observed_memory_delta_bytes(ok),'median');
    row.operator_storage_bytes=safe_stat(part.operator_storage_bytes(ok),'max');
    row.krylov_storage_peak_bytes=safe_stat(part.krylov_storage_peak_bytes(ok),'max');
    row.transform_workspace_peak_bytes=safe_stat(part.transform_workspace_peak_bytes(ok),'max');
    row.solver_transient_peak_bytes=safe_stat(part.solver_transient_peak_bytes(ok),'max');
    row.factor_storage_peak_bytes=safe_stat(part.factor_storage_peak_bytes(ok),'max');
    row.factor_storage_persistent_bytes=safe_stat(part.factor_storage_persistent_bytes(ok),'max');
    row.backend_iterations_median=safe_stat(part.backend_iterations(ok),'median');
    if ismember('gmres_nonzero_flag_fraction',part.Properties.VariableNames)
        row.gmres_nonzero_flag_fraction= ...
            safe_stat(part.gmres_nonzero_flag_fraction(ok),'median');
        row.gmres_flag_max=safe_stat(part.gmres_flag_max(ok),'max');
    else
        row.gmres_nonzero_flag_fraction=NaN;
        row.gmres_flag_max=NaN;
    end
    if isempty(representative)
        row.tt_rank_max=NaN; row.tt_rank_min=NaN; row.tt_rank_median=NaN;
        row.tt_rank_p90=NaN; row.tt_rank_ge_half_fraction=NaN;
        row.tt_rank_full_fraction=NaN;
    else
        row.tt_rank_max=representative.accepted_max_tt_rank;
        row.tt_rank_min=representative.accepted_min_tt_rank;
        row.tt_rank_median=representative.accepted_median_tt_rank;
        row.tt_rank_p90=representative.accepted_p90_tt_rank;
        row.tt_rank_ge_half_fraction=representative.tt_rank_ge_half_fraction;
        row.tt_rank_full_fraction=representative.tt_rank_full_fraction;
    end
    row.peak_trial_tt_rank=safe_stat(part.peak_trial_tt_rank(ok),'max');
    row.tt_application_storage_peak_bytes= ...
        safe_stat(part.tt_application_storage_peak_bytes(ok),'max');
    row.tt_application_storage_p90_bytes= ...
        safe_stat(part.tt_application_storage_p90_bytes(ok),'median');
    row.tt_application_storage_median_bytes= ...
        safe_stat(part.tt_application_storage_median_bytes(ok),'median');
    compression={'application_compression_bg_min','application_compression_bg_median', ...
        'application_compression_bg_max','application_compression_active_min', ...
        'application_compression_active_median','application_compression_active_max'};
    for q=1:numel(compression)
        row.(compression{q})=safe_stat(part.(compression{q})(ok),'median');
    end
    estimatesMax={'symbolic_factor_entries','estimated_single_factor_entries', ...
        'estimated_single_factor_bytes','estimated_cache_bytes', ...
        'actual_peak_factor_entries','actual_peak_factor_bytes', ...
        'actual_persistent_factor_entries','actual_persistent_factor_bytes'};
    for q=1:numel(estimatesMax)
        row.(estimatesMax{q})=safe_stat(part.(estimatesMax{q}),'max');
    end
    row.cached_factor_count=safe_stat(part.cached_factor_count(ok),'max');
    row.cached_factor_count_min=safe_stat(part.cached_factor_count(ok),'min');
    row.cached_factor_count_max=safe_stat(part.cached_factor_count(ok),'max');
    row.cache_decision_consistent=finite_values_consistent( ...
        part.cached_factor_count(ok));
    limitsMin={'available_memory_bytes','admissible_single_factor_bytes', ...
        'admissible_cache_bytes'};
    for q=1:numel(limitsMin)
        row.(limitsMin{q})=safe_stat(part.(limitsMin{q}),'min');
    end
    row.available_memory_bytes_max=safe_stat(part.available_memory_bytes,'max');
    row.admissible_single_factor_bytes_max= ...
        safe_stat(part.admissible_single_factor_bytes,'max');
    row.admissible_cache_bytes_max= ...
        safe_stat(part.admissible_cache_bytes,'max');
    row.memory_budget_consistent=finite_values_consistent( ...
        part.available_memory_bytes) && finite_values_consistent( ...
        part.admissible_single_factor_bytes) && finite_values_consistent( ...
        part.admissible_cache_bytes);
    row.max_eta_blk=safe_stat(part.max_eta_blk(ok),'max');
    row.max_true_block_residual=safe_stat(part.max_true_block_residual(ok),'max');
    rows{k}=row;
    skips(k)=all(part.status=="resource_skipped");
end
summary=vertcat(rows{:});
writetable(summary,fullfile(cfg.output_dir,'comparison_summary.csv'));
writetable(summary(skips,:),fullfile(cfg.output_dir,'resource_skips.csv'));
write_histories(done,cfg);
end

function write_histories(done,cfg)
outer=table(); blocks=table();
for k=1:numel(done)
    id=string(done(k).case_spec.id); rep=done(k).summary.repeat_id;
    if ~isempty(done(k).history)
        h=done(k).history; h.case_id=repmat(id,height(h),1);
        h.repeat_id=repmat(rep,height(h),1);
        h.run_id=repmat(string(done(k).summary.run_id),height(h),1);
        h.source_run_id=repmat(string(done(k).summary.source_run_id),height(h),1);
        h.case_random_seed=repmat(done(k).summary.case_random_seed,height(h),1);
        outer=[outer;h]; %#ok<AGROW>
    end
    if ~isempty(done(k).block_history)
        b=done(k).block_history; b.case_id=repmat(id,height(b),1);
        b.repeat_id=repmat(rep,height(b),1);
        b.run_id=repmat(string(done(k).summary.run_id),height(b),1);
        b.source_run_id=repmat(string(done(k).summary.source_run_id),height(b),1);
        b.case_random_seed=repmat(done(k).summary.case_random_seed,height(b),1);
        b.step_solver=repmat(string(done(k).case_spec.step_solver),height(b),1);
        b=standardize_block_history(b); blocks=[blocks;b]; %#ok<AGROW>
    end
end
if ~isempty(outer)
    writetable(outer,fullfile(cfg.output_dir,'outer_history.csv'));
end
if ~isempty(blocks), writetable(blocks,fullfile(cfg.output_dir,'block_history.csv')); end
end

function tf=finite_values_consistent(x)
x=x(isfinite(x));
tf=isempty(x) || isscalar(unique(x));
end

function value=local_iqr(x)
x=sort(x(isfinite(x)));
if isempty(x), value=NaN; return; end
value=local_quantile(x,.75)-local_quantile(x,.25);
end

function value=local_quantile(x,p)
if isscalar(x), value=x; return; end
position=1+(numel(x)-1)*p; lo=floor(position); hi=ceil(position);
value=x(lo)+(position-lo)*(x(hi)-x(lo));
end

function value=safe_stat(x,kind)
x=x(isfinite(x));
if isempty(x), value=NaN; return; end
switch kind
    case 'median', value=median(x);
    case 'min', value=min(x);
    case 'max', value=max(x);
end
end
