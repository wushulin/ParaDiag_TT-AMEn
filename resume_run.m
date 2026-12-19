function resume_run(runDirectory)
%RESUME_RUN Continue incomplete records in place without overwriting completed logs.
arguments
    runDirectory (1,:) char
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
if ~isfolder(runDirectory), runDirectory=fullfile(root,runDirectory); end
file=fullfile(runDirectory,'results.mat');
if ~isfile(file), error('CODE3:MissingResults','Missing %s.',file); end
loaded=load(file); cfg=loaded.cfg; cfg.root=root; cfg.output_dir=runDirectory;
if isfield(cfg,'parameter_study')
    error('CODE3:CalibrationResumeUnsupported', ...
        'Restart this parameter study with run_parameter_study and the original study argument.');
end
cfg=configure_tt_toolbox(cfg);
if isfield(cfg,'run_plan')
    resume_saved_plan(loaded,cfg,file);
    return;
end
if isfield(loaded,'results')
    records=loaded.results; cases=build_cases(cfg.profile,cfg);
    for k=1:numel(cases)
        if records(k).completed, continue; end
        records(k)=run_or_reuse_case(cases(k),cfg,1);
        records(k).summary.suite="theory";
        results=records; %#ok<MSNU>
        save(file,'results','cfg','-v7.3');
        write_results(records(1:k),cfg);
    end
    write_manifest(cfg,'theory','completed','');
elseif isfield(loaded,'runs')
    records=loaded.runs; cases=build_comparison_cases(cfg.profile,cfg);
    repetitions=cfg.comparison.repetitions;
    if strcmp(cfg.profile,'pilot'), repetitions=1; end
    cursor=0;
    for k=1:numel(cases)
        for repeatId=1:repetitions
            cursor=cursor+1;
            if records(cursor).completed, continue; end
            records(cursor)=run_or_reuse_case(cases(k),cfg,repeatId);
            records(cursor).summary.suite="comparison";
            runs=records; %#ok<MSNU>
            save(file,'runs','cfg','-v7.3');
            write_comparison_results(records(1:cursor),cfg);
        end
    end
    write_manifest(cfg,'comparison','completed','');
else
    error('CODE3:InvalidResults','results.mat contains neither results nor runs.');
end
end

function resume_saved_plan(loaded,cfg,file)
% Persist the exact ordered plan, including subset, repeat and seed.
if isfield(loaded,'results')
    records=loaded.results; variableName='results';
elseif isfield(loaded,'runs')
    records=loaded.runs; variableName='runs';
else
    error('CODE3:InvalidResults','results.mat contains neither results nor runs.');
end
plan=cfg.run_plan;
if numel(records)~=numel(plan)
    error('CODE3:ResumePlanMismatch', ...
        'The number of saved cases must match the run plan.');
end
[cfg,records]=complete_saved_warmups(cfg,records,variableName,file);
for cursor=1:numel(plan)
    if records(cursor).completed, continue; end
    c=plan(cursor).case_spec;
    [records(cursor),~]=run_or_reuse_case(c,cfg,plan(cursor).repeat_id);
    records(cursor).summary.suite=string(plan(cursor).suite);
    if strcmp(variableName,'results')
        results=records; %#ok<NASGU>
        save(file,'results','cfg','-v7.3');
    else
        runs=records; %#ok<NASGU>
        save(file,'runs','cfg','-v7.3');
    end
end
summary=table();
if strcmp(variableName,'runs')
    summary=write_comparison_results(records,cfg);
else
    write_results(records,cfg);
end
write_manifest(cfg,char(plan(1).suite),'completed','');
finalize_experiment_outputs(cfg.output_dir,char(plan(1).suite),cfg,records,summary);
end

function [cfg,records]=complete_saved_warmups(cfg,records,variableName,file)
if ~isfield(cfg,'warmup_plan') || isempty(cfg.warmup_plan), return; end
completed=field_or(cfg,'actual_warmup_count',0);
if completed>numel(cfg.warmup_plan)
    error('CODE3:WarmupPlanMismatch','Saved warmup count exceeds the plan.');
end
for warmupIndex=completed+1:numel(cfg.warmup_plan)
    c=cfg.warmup_plan(warmupIndex).case_spec;
    fprintf('[resume warmup %d/%d] %s seed %.0f\n',warmupIndex, ...
        numel(cfg.warmup_plan),c.id,c.case_random_seed);
    rng(c.case_random_seed,'twister');
    run_case(c,cfg);
    cfg.actual_warmup_count=warmupIndex;
    if strcmp(variableName,'results')
        results=records; %#ok<NASGU>
        save(file,'results','cfg','-v7.3');
    else
        runs=records; %#ok<NASGU>
        save(file,'runs','cfg','-v7.3');
    end
end
end

function value=field_or(s,name,fallback)
if isfield(s,name), value=s.(name); else, value=fallback; end
end
