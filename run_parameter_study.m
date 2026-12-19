function outputDir=run_parameter_study(group)
%RUN_PARAMETER_STUDY Run the Table 6.1 alpha/eta studies or supplementary ILUTP study.
arguments
    group (1,:) char {mustBeMember(group, ...
        {'calibrate_alpha','calibrate_eta','calibrate_ilu'})}='calibrate_alpha'
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
study=parameter_study_settings();
cfg=paper_settings('paper'); cfg.root=root; cfg=configure_tt_toolbox(cfg);
cfg=freeze_memory_budget(cfg); cfg.parameter_study=study;
cfg.run_id=[char(datetime('now','Format','yyyyMMdd_HHmmss')) '_' group];
cfg.output_dir=fullfile(root,'results','calibration',cfg.run_id);
if ~isfolder(cfg.output_dir), mkdir(cfg.output_dir); end
[cases,counts]=calibration_cases(group,cfg,study);
for k=1:numel(cases), cases(k).planned_repetitions=counts(k); end
repeats=expand_repeats(cases,counts,cfg);
cfg.registered_case_count=numel(cases); cfg.planned_run_count=numel(repeats);
cfg.warmup_plan=build_backend_warmup_plan(cases,cfg,true);
cfg.planned_warmup_count=numel(cfg.warmup_plan); cfg.actual_warmup_count=0;
runs=repmat(empty_case_result(),numel(repeats),1);
save(fullfile(cfg.output_dir,'results.mat'),'runs','cfg','-v7.3');
collection=['calibration_' group]; write_manifest(cfg,collection,'running','');
try
    for w=1:numel(cfg.warmup_plan)
        c=cfg.warmup_plan(w).case_spec;
        rng(c.case_random_seed,'twister'); run_case(c,cfg);
        cfg.actual_warmup_count=cfg.actual_warmup_count+1;
    end
    for q=1:numel(repeats)
        c=cases(repeats(q).case_index);
        c.case_random_seed=repeats(q).case_random_seed;
        fprintf('[%d/%d] %s repeat %d\n',q,numel(repeats),c.id,repeats(q).repeat_id);
        [runs(q),~]=run_or_reuse_case(c,cfg,repeats(q).repeat_id);
        runs(q).summary.suite=string(collection);
        save(fullfile(cfg.output_dir,'results.mat'),'runs','cfg','-v7.3');
    end
    write_comparison_results(runs,cfg);
    write_manifest(cfg,collection,'completed',study.note);
    write_ranking(cfg.output_dir,group);
    export_table_6_1(cfg,group);
catch ME
    write_manifest(cfg,collection,'failed',ME.message); rethrow(ME);
end

fprintf('Calibration completed: %s\n',cfg.output_dir);
outputDir=cfg.output_dir;
end

function export_table_6_1(cfg,group)
%EXPORT_TABLE_6_1 Export the Table 6.1 calibration data.
if ~ismember(group,{'calibrate_alpha','calibrate_eta'}), return; end
outputDir=fullfile(cfg.root,'results','paper_tables');
if ~isfolder(outputDir), mkdir(outputDir); end
switch group
    case 'calibrate_alpha'
        name='table_6_1_alpha_calibration.csv';
    case 'calibrate_eta'
        name='table_6_1_eta_calibration.csv';
end
source=fullfile(cfg.output_dir,'comparison_summary.csv');
target=fullfile(outputDir,name);
copyfile(source,target,'f');
fprintf('Table 6.1 data written to: %s\n',target);
end

function [cases,counts]=calibration_cases(group,cfg,study)
pool=build_comparison_cases('paper',cfg);
switch group
    case 'calibrate_alpha'
        base=select_one(pool,'E1_regular_constant',study.alpha_grid,'ttamen');
        alphaTheory=theory_alpha(base.Nt,study);
        values=[alphaTheory,study.alpha_candidates];
        validate_alpha_values(values,'alpha_candidates');
        cases=repmat(base,numel(values),1);
        for q=1:numel(values)
            cases(q).alpha=values(q);
            if q==1
                cases(q).alpha_delta_candidate=study.theory_delta;
                cases(q).alpha_label='ath';
            else
                cases(q).alpha_delta_candidate=NaN;
                cases(q).alpha_label=alpha_label(values(q));
            end
            cases(q)=finish_case(cases(q),'alpha',values(q),cfg);
        end
    case 'calibrate_eta'
        require_finite(study.approved_alpha,'Alpha for the tolerance study');
        validate_alpha_values(study.approved_alpha,'approved_alpha');
        base=select_one(pool,'E1_regular_constant',study.eta_grid,'ttamen');
        values=study.eta_candidates; cases=repmat(base,numel(values),1);
        for q=1:numel(values)
            cases(q).alpha_delta_candidate=NaN;
            cases(q).alpha=study.approved_alpha;
            cases(q).alpha_label=alpha_label(study.approved_alpha);
            cases(q).eta_target=values(q);
            cases(q)=finish_case(cases(q),'eta',values(q),cfg);
        end
    case 'calibrate_ilu'
        require_finite(study.approved_delta,'Delta for the ILUTP study');
        require_finite(study.approved_eta,'Eta for the ILUTP study');
        base=select_one(pool,'E3_variable_medium',study.ilu_grid,'sparse_iterative');
        values=study.ilu_droptol_candidates; cases=repmat(base,numel(values),1);
        for q=1:numel(values)
            cases(q).alpha_delta_candidate=study.approved_delta;
            cases(q).alpha=study.approved_delta*(cases(q).Nt+2)^(-3/2);
            cases(q).eta_target=study.approved_eta;
            cases(q).ilu_droptol=values(q);
            cases(q)=finish_case(cases(q),'droptol',values(q),cfg);
        end
end
counts=repmat(study.repetitions,numel(cases),1);
end

function c=finish_case(c,name,value,cfg)
if ismember(name,{'alpha','eta'})
    c.analysis_group='paper_parameter_sensitivity';
    c.analysis_tags={'table_6_1','parameter_sensitivity'};
else
    c.analysis_group='supplementary_parameter_sensitivity';
    c.analysis_tags={'supplementary','ilutp_sensitivity'};
end
budget=block_residual_budget(c.Nt,c.alpha,cfg);
c.chi_upper=budget.chi_upper; c.kappa_V=budget.kappa_V;
c.eta_bound_limit=budget.eta_bound_limit;
c.bound_budget_valid=budget.valid && c.eta_target<=budget.eta_bound_limit;
tag=strrep(sprintf('%.3g',value),'.','p'); tag=strrep(tag,'-','m');
c.shared_run_key=sprintf('cal_%s_%s_N%d_Nt%d',name,tag,c.N,c.Nt);
c.id=sprintf('%s_%s',c.shared_run_key,c.step_solver);
end

function alpha=theory_alpha(Nt,study)
alpha=study.theory_delta*(Nt+2)^(-3/2);
end

function label=alpha_label(alpha)
label=['a' strrep(strrep(sprintf('%.0e',alpha),'-','m'),'+','')];
end

function validate_alpha_values(values,name)
if isempty(values) || any(~isfinite(values)) || any(values<=0) || any(values>=1)
    error('CODE3:InvalidAlpha','%s must contain finite values strictly between 0 and 1.',name);
end
if numel(unique(values))~=numel(values)
    error('CODE3:InvalidAlpha','%s contains duplicate alpha values.',name);
end
end

function c=select_one(pool,kind,grid,method)
use=strcmp({pool.problem_kind},kind) & [pool.N]==grid(1) & ...
    [pool.Nt]==grid(2) & strcmp({pool.step_solver},method);
c=pool(use);
if numel(c)~=1
    error('CODE3:CalibrationRegistry','Expected one %s %s case at (%d,%d).', ...
        kind,method,grid(1),grid(2));
end
end

function require_finite(value,name)
if ~isfinite(value)
    error('CODE3:InvalidStudyParameter', ...
        '%s must be finite in config/parameter_study_settings.m.',name);
end
end

function repeats=expand_repeats(cases,counts,cfg)
repeats=repmat(struct('case_index',0,'repeat_id',0,'case_random_seed',NaN),sum(counts),1);
cursor=0;
for k=1:numel(cases)
    for r=1:counts(k)
        cursor=cursor+1; repeats(cursor).case_index=k; repeats(cursor).repeat_id=r;
        repeats(cursor).case_random_seed=cfg.comparison_random_seeds(r);
    end
end
end

function write_ranking(outputDir,group)
t=readtable(fullfile(outputDir,'comparison_summary.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
t=sortrows(t,'time_median');
fid=fopen(fullfile(outputDir,'candidate_ranking.txt'),'w','n','UTF-8');
fprintf(fid,'Parameter-study ranking: %s\n',group);
fprintf(fid,'Candidates are ordered by median wall-clock time.\n\n');
for q=1:height(t)
    fprintf(fid,'%d. %s | status=%s | median wall-clock time=%.6g | Iter=%.6g | RelRes=%.6g\n', ...
        q,t.case_id(q),t.status(q),t.time_median(q), ...
        t.outer_iterations_representative(q),t.final_true_relative_residual(q));
end
fclose(fid);
end

function x=empty_case_result()
x=struct('case_spec',struct(),'resource',struct(),'setup',struct(), ...
    'summary',struct(),'operator',struct(),'history',table(), ...
    'block_history',table(),'observables',struct(),'solution',[], ...
    'completed',false);
end
