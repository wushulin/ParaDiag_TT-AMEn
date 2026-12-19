function outputDir=run_experiments(varargin)
%RUN_EXPERIMENTS Run Example 2.1, E1/E2/E3/Q, or Figure 6.1.
% E1/E2/E3 produce Tables 6.2--6.4; Q produces Table 6.5.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
groups=normalize_groups(varargin);
outputDirs=cell(size(groups));
for k=1:numel(groups), outputDirs{k}=run_group(groups{k},root); end
if isscalar(outputDirs), outputDir=outputDirs{1}; else, outputDir=outputDirs; end
end

function groups=normalize_groups(requested)
allowed={'example_2_1','e1','e2','e3','q','figure_6_1','pilot','methods','fair_lu', ...
    'iterative','eta_shared_seeds','eta_tradeoff','eta_confirm_e2','all'};
if isempty(requested), requested={'all'}; end
groups=cell(size(requested));
for k=1:numel(requested)
    value=requested{k};
    if ~(ischar(value) || (isstring(value) && isscalar(value)))
        error('CODE3:InvalidExperimentGroup', ...
            'Each experiment group must be a character vector or scalar string.');
    end
    groups{k}=lower(char(string(value)));
    if ~ismember(groups{k},allowed)
        error('CODE3:InvalidExperimentGroup', ...
            'Unknown experiment group %s.',char(string(value)));
    end
end
if any(strcmp(groups,'all'))
    if numel(groups)~=1
        error('CODE3:AllGroupCombination', ...
            '''all'' cannot be combined with other experiment groups.');
    end
    groups={'e1','e2','e3','q'};
end
if numel(unique(string(groups)))~=numel(groups)
    error('CODE3:DuplicateExperimentGroup', ...
        'Each experiment group may be requested only once.');
end
end

function outputDir=run_group(group,root)
if strcmp(group,'example_2_1')
    outputDir=run_example_2_1(); return;
end
profile='paper';
if strcmp(group,'pilot'), profile='pilot'; end
cfg=paper_settings(profile); cfg.root=root; cfg=configure_tt_toolbox(cfg);
% Freeze one available-memory snapshot for the whole batch.
cfg=freeze_memory_budget(cfg);
cfg.run_id=[char(datetime('now','Format','yyyyMMdd_HHmmss')) '_' group];
cfg.output_dir=fullfile(root,'results','revision',cfg.run_id);
outputDir=cfg.output_dir;
if ~isfolder(outputDir), mkdir(outputDir); end
[cases,repeats]=revision_cases(group,cfg);
if ismember(group,{'e1','e2','e3'})
    cfg.amen_figure_case_id=select_amen_figure_case(cases,group);
end
cfg.registered_case_count=numel(cases);
cfg.planned_run_count=numel(repeats);
cfg.run_plan=make_run_plan(cases,repeats,cfg,['revision_' group]);
% Apply solver warm-up to performance comparisons.
useWarmup=strcmp(profile,'paper') && ~strcmp(group,'figure_6_1');
cfg.warmup_plan=build_backend_warmup_plan(cases,cfg,useWarmup);
cfg.planned_warmup_count=numel(cfg.warmup_plan);
cfg.actual_warmup_count=0;
runs=repmat(empty_case_result(),numel(repeats),1);
% Save the run plan and initial records for resumption.
save(fullfile(cfg.output_dir,'results.mat'),'runs','cfg','-v7.3');
write_manifest(cfg,['revision_' group],'running','');
try
    if strcmp(profile,'paper') && cfg.comparison.warmup_repetitions>0
        for warmupIndex=1:numel(cfg.warmup_plan)
            warmCase=cfg.warmup_plan(warmupIndex).case_spec;
            fprintf('[warmup %d/%d] %s seed %.0f\n',warmupIndex, ...
                numel(cfg.warmup_plan),warmCase.id,warmCase.case_random_seed);
            rng(warmCase.case_random_seed,'twister');
            run_case(warmCase,cfg); % Untimed warm-up
            cfg.actual_warmup_count=cfg.actual_warmup_count+1;
            save(fullfile(cfg.output_dir,'results.mat'),'runs','cfg','-v7.3');
        end
    end
    for q=1:numel(cfg.run_plan)
        entry=cfg.run_plan(q);
        c=entry.case_spec;
        fprintf('[%d/%d] %s repeat %d seed %.0f\n',q,numel(cfg.run_plan), ...
            c.id,entry.repeat_id,c.case_random_seed);
        % Reuse a prior computation only when the complete case hash matches.
        [runs(q),~]=run_or_reuse_case(c,cfg,entry.repeat_id);
        runs(q).summary.suite=entry.suite;
        save(fullfile(cfg.output_dir,'results.mat'),'runs','cfg','-v7.3');
    end
    summary=write_comparison_results(runs,cfg);
    write_manifest(cfg,['revision_' group],'completed','');
    finalize_experiment_outputs(cfg.output_dir,['revision_' group],cfg,runs,summary);
    if strcmp(group,'eta_tradeoff')
        write_eta_tradeoff_summary(cfg.output_dir,cfg);
    elseif strcmp(group,'eta_confirm_e2')
        write_eta_tradeoff_summary(cfg.output_dir,cfg);
    end
    fprintf('Completed. Result directory: %s\n',cfg.output_dir);
catch ME
    write_manifest(cfg,['revision_' group],'failed',ME.message);
    rethrow(ME);
end
end

function id=select_amen_figure_case(cases,group)
use=strcmp({cases.step_solver},'ttamen') & strcmp({cases.outer_solver},'fgmres');
if strcmp(group,'e3')
    use=use & [cases.N]==48 & [cases.Nt]==48 & strcmp({cases.medium_case},'Q4');
else
    use=use & [cases.N]==63 & [cases.Nt]==64;
end
if nnz(use)~=1
    error('CODE3:AMEnFigureCase','Expected one AMEn figure case for %s.',upper(group));
end
id=cases(use).id;
end

function plan=make_run_plan(cases,repeats,cfg,suite)
plan=repmat(struct('case_spec',struct(),'repeat_id',0, ...
    'suite',string(suite)),numel(repeats),1);
for q=1:numel(repeats)
    c=cases(repeats(q).case_index);
    if isfinite(repeats(q).case_random_seed)
        c.case_random_seed=repeats(q).case_random_seed;
    else
        c.case_random_seed=formal_seed(cfg,repeats(q).repeat_id);
    end
    plan(q).case_spec=c;
    plan(q).repeat_id=repeats(q).repeat_id;
end
end

function [cases,repeats]=revision_cases(group,cfg)
collection='paper';
if strcmp(group,'pilot'), collection='pilot'; end
pool=build_comparison_cases(collection,cfg);
switch group
    case 'pilot'
        use=strcmp({pool.problem_kind},'E3_variable_medium') & ...
            ismember({pool.step_solver},{'ttamen','sparse_direct','sparse_iterative'});
        cases=pool(use); counts=ones(1,numel(cases));
    case 'fair_lu'
        use=strcmp({pool.step_solver},'sparse_direct') & ...
            ((strcmp({pool.problem_kind},'E2_lprism_impulse') & [pool.N]==31) | ...
             (strcmp({pool.problem_kind},'E3_variable_medium') & [pool.N]==32));
        cases=pool(use); counts=repmat(cfg.comparison.repetitions,1,numel(cases));
    case 'methods'
        isE2=strcmp({pool.problem_kind},'E2_lprism_impulse') & ...
            ismember([pool.N],[15,31]) & ...
            ismember({pool.step_solver},{'ttamen','sparse_direct'});
        isE3=strcmp({pool.problem_kind},'E3_variable_medium') & ...
            ((ismember([pool.N],[16,32]) & ...
              ismember({pool.step_solver},{'ttamen','sparse_direct','sparse_iterative'})) | ...
             ([pool.N]==48 & ismember({pool.step_solver},{'ttamen','sparse_iterative'})));
        cases=pool(isE2 | isE3);
        counts=arrayfun(@(c) repetitions_for(c,cfg),cases);
    case {'e1','e2','e3'}
        [cases,counts]=build_example_cases(group,cfg);
    case 'figure_6_1'
        % Use the same theoretical alpha for both residual-bound curves.
        cases=build_figure_6_1_cases(cfg);
        counts=ones(1,numel(cases));
    case 'q'
        [cases,counts]=build_medium_cases(cfg);
    case 'iterative'
        use=strcmp({pool.step_solver},'sparse_iterative') & ...
            ismember([pool.N],[16,32,48]);
        cases=pool(use); counts=arrayfun(@(c) repetitions_for(c,cfg),cases);
    case 'eta_shared_seeds'
        base=pool(strcmp({pool.problem_kind},'E1_regular_constant') & ...
            strcmp({pool.step_solver},'ttamen') & [pool.N]==63);
        base=base(1); base.case_random_seed=NaN; eta=[1e-4,1e-6,1e-7];
        cases=repmat(base,numel(eta),1);
        for e=1:numel(eta)
            cases(e).eta_target=eta(e);
            cases(e).id=sprintf('%s_eta%s_shared_seeds',base.shared_run_key, ...
                strrep(sprintf('%.0e',eta(e)),'-','m'));
        end
        counts=repmat(numel(cfg.random_seeds),1,numel(cases));
    case 'eta_tradeoff'
        % Compare block tolerances on the Q4 medium using three fixed seeds.
        use=strcmp({pool.problem_kind},'E3_variable_medium') & ...
            strcmp({pool.step_solver},'ttamen') & [pool.N]==32 & [pool.Nt]==32 & ...
            strcmp({pool.medium_case},'Q4');
        base=pool(use);
        if numel(base)~=1
            error('CODE3:EtaTradeoffRegistry', ...
                'Expected one E3-Q4 TT-AMEn case at (32,32).');
        end
        eta=[1e-4,1e-5,1e-6,1e-7];
        cases=repmat(base,numel(eta),1);
        for e=1:numel(eta)
            cases(e).eta_target=eta(e);
            cases(e).analysis_group='eta_tradeoff';
            cases(e).analysis_tags={'eta_tradeoff','comparison'};
            budget=block_residual_budget(cases(e).Nt,cases(e).alpha,cfg);
            cases(e).chi_upper=budget.chi_upper;
            cases(e).kappa_V=budget.kappa_V;
            cases(e).eta_bound_limit=budget.eta_bound_limit;
            cases(e).bound_budget_valid=budget.valid && ...
                cases(e).eta_target<=budget.eta_bound_limit;
            etaTag=strrep(sprintf('%.0e',eta(e)),'-','m');
            cases(e).shared_run_key=sprintf( ...
                'E3_variable_medium_N32_Nt32_ath_fgmres_eta%s_Q4',etaTag);
            cases(e).id=sprintf('%s_ttamen',cases(e).shared_run_key);
        end
        counts=repmat(cfg.comparison.repetitions,1,numel(cases));
    case 'eta_confirm_e2'
        % Evaluate TT-AMEn block tolerances on E1, E2, and E3.
        use=strcmp({pool.problem_kind},'E2_lprism_impulse') & ...
            strcmp({pool.step_solver},'ttamen') & [pool.N]==31 & [pool.Nt]==32;
        base=pool(use);
        if numel(base)~=1
            error('CODE3:EtaConfirmE2Registry', ...
                'Expected one E2 TT-AMEn case at (31,32).');
        end
        eta=[1e-5,1e-6];
        cases=repmat(base,numel(eta),1);
        for e=1:numel(eta)
            cases(e).eta_target=eta(e);
            cases(e).analysis_group='eta_confirm_e2';
            cases(e).analysis_tags={'eta_confirm_e2','comparison'};
            budget=block_residual_budget(cases(e).Nt,cases(e).alpha,cfg);
            cases(e).chi_upper=budget.chi_upper;
            cases(e).kappa_V=budget.kappa_V;
            cases(e).eta_bound_limit=budget.eta_bound_limit;
            cases(e).bound_budget_valid=budget.valid && ...
                cases(e).eta_target<=budget.eta_bound_limit;
            etaTag=strrep(sprintf('%.0e',eta(e)),'-','m');
            cases(e).shared_run_key=sprintf( ...
                'E2_lprism_impulse_N31_Nt32_ath_fgmres_eta%s',etaTag);
            cases(e).id=sprintf('%s_ttamen',cases(e).shared_run_key);
        end
        counts=repmat(cfg.comparison.repetitions,1,numel(cases));
end
repeats=repmat(struct('case_index',0,'repeat_id',0, ...
    'case_random_seed',NaN),sum(counts),1);
cursor=0;
for k=1:numel(cases)
    cases(k).planned_repetitions=counts(k);
    for r=1:counts(k)
        cursor=cursor+1; repeats(cursor).case_index=k; repeats(cursor).repeat_id=r;
        if strcmp(group,'eta_shared_seeds')
            repeats(cursor).case_random_seed=cfg.random_seeds(r);
        end
    end
end
end

function n=repetitions_for(c,cfg)
if c.N>=48, n=cfg.comparison.long_case_repetitions;
else, n=cfg.comparison.repetitions;
end
end

function seed=formal_seed(cfg,repeatId)
if repeatId<=numel(cfg.comparison_random_seeds)
    seed=cfg.comparison_random_seeds(repeatId);
else
    seed=cfg.random_seed+repeatId-1;
end
end

function x=empty_case_result()
x=struct('case_spec',struct(),'resource',struct(),'setup',struct(), ...
    'summary',struct(),'operator',struct(),'history',table(), ...
    'block_history',table(),'observables',struct(),'solution',[], ...
    'completed',false);
end

function write_eta_tradeoff_summary(outputDir,cfg)
summaryFile=fullfile(outputDir,'comparison_summary.csv');
rawFile=fullfile(outputDir,'raw_runs.csv');
if ~isfile(summaryFile) || ~isfile(rawFile)
    error('CODE3:EtaTradeoffOutput', ...
        'Missing comparison_summary.csv or raw_runs.csv in %s.',outputDir);
end
s=readtable(summaryFile,'TextType','string','VariableNamingRule','preserve');
r=readtable(rawFile,'TextType','string','VariableNamingRule','preserve');
if contains(string(outputDir),'eta_confirm_e2')
    outputStem='eta_confirm_e2';
    heading='E2 (N,Nt)=(31,32) TT-AMEn eta confirmation';
else
    outputStem='eta_tradeoff';
    heading='E3-Q4 (N,Nt)=(32,32) TT-AMEn eta tradeoff';
end
n=height(s);
theoryValid=false(n,1);
residualTargetMet=false(n,1);
allRunsConverged=false(n,1);
eligible=false(n,1);
for k=1:n
    hit=r.case_id==s.case_id(k);
    if ~any(hit), continue; end
    theoryValid(k)=all(logical(r.bound_budget_valid(hit)));
    residualTargetMet(k)=all(r.final_true_relative_residual(hit)<=cfg.outer_tol);
    allRunsConverged(k)=all(ismember(r.status(hit), ...
        ["converged","happy_breakdown","initial_residual_zero", ...
         "exact_zero_residual"]));
    eligible(k)=theoryValid(k) && residualTargetMet(k) && allRunsConverged(k);
end
out=table(s.case_id,s.eta_target,theoryValid,residualTargetMet, ...
    allRunsConverged,eligible,s.outer_iterations_min,s.outer_iterations_max, ...
    s.final_true_relative_residual_min,s.final_true_relative_residual_max, ...
    s.time_median,s.time_min,s.time_max,s.step_b_time_median, ...
    s.tt_rank_max_over_repetitions,s.accounted_storage_bytes, ...
    'VariableNames',{'case_id','eta_target','theory_valid', ...
    'residual_target_met','all_runs_converged','eligible', ...
    'iter_min','iter_max','relres_min','relres_max','cpu_median', ...
    'cpu_min','cpu_max','step_b_median','tt_rank_max','modeled_peak_bytes'});
out=sortrows(out,{'eligible','cpu_median'},{'descend','ascend'});
writetable(out,fullfile(outputDir,[outputStem '_summary.csv']));

fid=fopen(fullfile(outputDir,[outputStem '_ranking.txt']),'w','n','UTF-8');
if fid<0, error('CODE3:EtaTradeoffOutput','Cannot write ranking file.'); end
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',heading);
fprintf(fid,['Eligible means: all repetitions converged, final original-system ', ...
    'relative residual <= %.1e, and the theoretical block budget is valid.\n\n'],cfg.outer_tol);
for k=1:height(out)
    fprintf(fid,['%d. eta=%.0e | eligible=%d | theory=%d | residual=%d | ', ...
        'Iter=%.0f--%.0f | median wall-clock time=%.6g | RelRes max=%.6g | rank max=%.0f\n'], ...
        k,out.eta_target(k),out.eligible(k),out.theory_valid(k), ...
        out.residual_target_met(k),out.iter_min(k),out.iter_max(k), ...
        out.cpu_median(k),out.relres_max(k),out.tt_rank_max(k));
end
best=find(out.eligible,1,'first');
if isempty(best)
    fprintf(fid,'\nNo candidate met the convergence and residual criteria.\n');
else
    fprintf(fid,'\nFastest eligible candidate for this case: eta=%.0e.\n',out.eta_target(best));
end
end
