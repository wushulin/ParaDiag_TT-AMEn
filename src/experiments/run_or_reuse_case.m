function [result,reused]=run_or_reuse_case(c,cfg,repeatId)
%RUN_OR_REUSE_CASE Run a case or load completed results with a matching hash.
hash=case_run_hash(c,cfg,repeatId);
if isfield(c,'case_random_seed') && isfinite(c.case_random_seed)
    caseSeed=double(c.case_random_seed);
else
    caseSeed=double(cfg.random_seed)+double(repeatId)-1;
end
rng(caseSeed,'twister');
cacheDir=fullfile(cfg.root,'results','_shared_runs',hash);
cacheFile=fullfile(cacheDir,'result.mat');
reused=false;
freshTiming=isfield(cfg,'amen_figure_case_id') && strcmp(c.id,cfg.amen_figure_case_id);
if ~freshTiming && isfile(cacheFile)
    % Save the case hash with the cached result.
    saved=load(cacheFile,'result','hash');
    if strcmp(saved.hash,hash)
        result=saved.result; reused=true;
    end
end
if ~reused
    result=run_case(c,cfg);
    % Cache completed runs with a recorded status.
    cacheable=any(string(result.summary.status)== ...
        ["converged","happy_breakdown","initial_residual_zero","exact_zero_residual", ...
        "outer_not_converged","inner_residual_failed"]);
    if cacheable && ~freshTiming
        if ~isfolder(cacheDir), mkdir(cacheDir); end
        save(cacheFile,'result','hash','-v7.3');
    end
end
result.case_spec=c;
if ~isfield(result,'setup'), result.setup=struct(); end
if isfield(result.summary,'run_id')
    result.summary.source_run_id=result.summary.run_id;
else
    result.summary.source_run_id="";
end
result.summary.run_id=string(cfg.run_id);
result.summary.case_id=string(c.id);
result.summary.problem_kind=string(c.problem_kind);
result.summary.analysis_group=string(c.analysis_group);
result.summary.outer_solver=string(c.outer_solver);
result.summary.step_solver=string(c.step_solver);
result.summary.repeat_id=repeatId;
result.summary.suite_config_hash=string(scientific_config_hash(cfg));
result.summary.case_run_hash=string(hash);
result.summary.config_hash=string(hash); % Case hash; pairing uses case_run_hash
result.summary.planned_repetitions=field_or(c,'planned_repetitions',NaN);
result.summary.case_random_seed=caseSeed;
result.summary.reused_run=reused;
if ~isfield(result.summary,'cached_factor_count')
    result.summary.cached_factor_count=field_or(result.setup,'cached_factor_count',NaN);
end
if ~isfield(result.summary,'gmres_nonzero_flag_fraction')
    result.summary.gmres_nonzero_flag_fraction=NaN;
    result.summary.gmres_flag_max=NaN;
    if ~isempty(result.block_history) && ...
            ismember('gmres_flag',result.block_history.Properties.VariableNames)
        flags=result.block_history.gmres_flag;
        flags=flags(isfinite(flags));
        if ~isempty(flags)
            result.summary.gmres_nonzero_flag_fraction=nnz(flags~=0)/numel(flags);
            result.summary.gmres_flag_max=max(flags);
        end
    end
end
end

function value=field_or(s,name,fallback)
if isfield(s,name), value=s.(name); else, value=fallback; end
end
