function outputDir=build_comparison_outputs(directDir,outputDir,preserveFigure61,selection)
%BUILD_COMPARISON_OUTPUTS Export one independently computed E1, E2, or E3 table.
% With selection='all', export all direct-comparison groups.
arguments
    directDir (1,:) char
    outputDir (1,:) char = ''
    preserveFigure61 (1,1) logical = true
    selection (1,:) char {mustBeMember(selection,{'all','E1','E2','E3'})} = 'all'
end
if ~preserveFigure61
    error('CODE3:Figure61Separate', ...
        ['Figure 6.1 is a separate alpha_th diagnostic. Run ', ...
         'run_experiments(''figure_6_1'') instead.']);
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
cfg=paper_settings('paper');
manifest=read_manifest(fullfile(directDir,'run_manifest.json'));
if strcmp(selection,'all')
    expectedCollection='revision_direct';
else
    expectedCollection=['revision_' lower(selection)];
end
if ~strcmp(manifest.status,'completed') || ...
        ~strcmp(manifest.collection,expectedCollection)
    error('CODE3:InvalidDirectRun', ...
        'Expected a completed comparison run (%s).',selection);
end
if manifest.actual_warmup_count~=manifest.planned_warmup_count
    error('CODE3:DirectWarmup','Warmup plan is incomplete.');
end

summary=readtable(fullfile(directDir,'comparison_summary.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
raw=readtable(fullfile(directDir,'raw_runs.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
required={'problem_kind','N','Nt','outer_solver','step_solver','status', ...
    'planned_repetitions','completed_repetitions','repetition_plan_complete', ...
    'time_median','step_b_time_median','outer_iterations_representative', ...
    'final_true_relative_residual','pde_error_Linf_L2h','hardware_id', ...
    'suite_config_hash','case_id','representative_repeat_id'};
missing=setdiff(required,summary.Properties.VariableNames);
if ~isempty(missing)
    error('CODE3:DirectSchema','Missing summary columns: %s',strjoin(missing,', '));
end
if any(~summary.repetition_plan_complete) || ...
        any(summary.completed_repetitions~=summary.planned_repetitions)
    error('CODE3:DirectIncomplete','The direct comparison repetition plan is incomplete.');
end
if numel(unique(summary.hardware_id))~=1 || ...
        numel(unique(summary.suite_config_hash))~=1
    error('CODE3:DirectMixedProtocol', ...
        'Direct comparison rows do not share one hardware/protocol.');
end
require_raw_memory_schema(raw);

if isempty(outputDir), outputDir=fullfile(root,'results','paper_tables'); end
if ~isfolder(outputDir), mkdir(outputDir); end
files={};
if ismember(selection,{'all','E1'})
    e1=make_e1(summary,raw,cfg);
    files{end+1}='table_6_2_ttamen_vs_dst.csv'; %#ok<AGROW>
    writetable(e1,fullfile(outputDir,files{end}));
end
if ismember(selection,{'all','E2'})
    e2=make_residual_table(summary,raw,cfg,'E2_lprism_impulse', ...
        'sparse_direct','lu');
    files{end+1}='table_6_3_ttamen_vs_sparse_lu.csv'; %#ok<AGROW>
    writetable(e2,fullfile(outputDir,files{end}));
end
if ismember(selection,{'all','E3'})
    e3=make_residual_table(summary,raw,cfg,'E3_variable_medium', ...
        'sparse_iterative','gmres_ilutp');
    files{end+1}='table_6_4_ttamen_vs_gmres_ilutp.csv'; %#ok<AGROW>
    writetable(e3,fullfile(outputDir,files{end}));
end
outManifest=struct('schema_version',1,'created_at',char(datetime('now')), ...
    'source_directory',directDir,'source_collection',manifest.collection, ...
    'selection',selection, ...
    'hardware_id',manifest.hardware_id, ...
    'suite_config_hash',manifest.suite_config_hash, ...
    'timing_protocol',['one untimed call per backend on its smallest registered ', ...
    'grid; three independent repetitions per formal configuration; ', ...
    'successful-run medians'], ...
    'speedup_definition','baseline median total wall-clock time / TT-AMEn median total wall-clock time', ...
    'figure_6_1_preserved',preserveFigure61,'files',{files});
manifestName=[lower(selection) '_output_manifest.json'];
write_json(fullfile(outputDir,manifestName),outManifest);
fprintf('%s paper data written to: %s\n',selection,outputDir);
end

function out=make_e1(s,raw,cfg)
grids=cfg.direct.grids.E1_regular_constant; n=size(grids,1);
N=grids(:,1); Nt=grids(:,2);
ttError=nan(n,1); ttIter=nan(n,1);
ttCpu=nan(n,1); ttTb=nan(n,1); dstError=nan(n,1);
dstIter=nan(n,1); dstCpu=nan(n,1);
dstTb=nan(n,1); ttMem=nan(n,1); dstMem=nan(n,1); speedup=nan(n,1);
rankRows=table();
for k=1:n
    tt=one(s,'E1_regular_constant',N(k),Nt(k),'fgmres','ttamen');
    dst=one(s,'E1_regular_constant',N(k),Nt(k),'fgmres','dst');
    require_success(tt); require_success(dst); same_problem_protocol(tt,dst);
    ttError(k)=tt.pde_error_Linf_L2h; ttIter(k)=tt.outer_iterations_representative;
    ttCpu(k)=tt.time_median; ttTb(k)=tt.step_b_time_median;
    ttMem(k)=memory_gib(tt,raw);
    rankRows=[rankRows;tt]; %#ok<AGROW>
    dstError(k)=dst.pde_error_Linf_L2h; dstIter(k)=dst.outer_iterations_representative;
    dstCpu(k)=dst.time_median; dstTb(k)=dst.step_b_time_median;
    dstMem(k)=memory_gib(dst,raw);
    speedup(k)=dstCpu(k)/ttCpu(k);
end
h=1./(N+1); ttOrder=orders(ttError,h); dstOrder=orders(dstError,h);
out=table(N,Nt,ttError,ttOrder,ttIter,ttCpu,ttTb,ttMem, ...
    dstError,dstOrder,dstIter,dstCpu,dstTb,dstMem,speedup, ...
    'VariableNames',{'N','Nt','tt_error','tt_order','tt_iter', ...
    'tt_cpu_seconds','tt_step_b_seconds','tt_mem_b_gib','dst_error','dst_order','dst_iter', ...
    'dst_cpu_seconds','dst_step_b_seconds','dst_mem_b_gib','speedup_dst_over_tt'});
out=append_tt_rank_statistics(out,rankRows);
end

function out=make_residual_table(s,raw,cfg,kind,baseline,baselinePrefix)
grids=cfg.direct.grids.(kind); n=size(grids,1);
N=grids(:,1); Nt=grids(:,2);
ttRelRes=nan(n,1); ttIter=nan(n,1); ttCpu=nan(n,1); ttTb=nan(n,1);
baseRelRes=nan(n,1); baseIter=nan(n,1); baseCpu=nan(n,1);
baseTb=nan(n,1); ttMem=nan(n,1); baseMem=nan(n,1);
speedup=nan(n,1); baseStatus=strings(n,1);
rankRows=table();
for k=1:n
    tt=one(s,kind,N(k),Nt(k),'fgmres','ttamen');
    base=one(s,kind,N(k),Nt(k),'fgmres',baseline);
    require_success(tt); same_problem_protocol(tt,base);
    ttRelRes(k)=tt.final_true_relative_residual;
    ttIter(k)=tt.outer_iterations_representative;
    ttCpu(k)=tt.time_median; ttTb(k)=tt.step_b_time_median;
    ttMem(k)=memory_gib(tt,raw);
    rankRows=[rankRows;tt]; %#ok<AGROW>
    baseStatus(k)=base.status;
    if is_success(base.status)
        baseRelRes(k)=base.final_true_relative_residual;
        baseIter(k)=base.outer_iterations_representative;
        baseCpu(k)=base.time_median; baseTb(k)=base.step_b_time_median;
        baseMem(k)=memory_gib(base,raw);
        speedup(k)=baseCpu(k)/ttCpu(k);
    elseif base.status~="resource_skipped"
        error('CODE3:DirectBaselineFailure', ...
            '%s N=%d has unsupported status %s.',kind,N(k),base.status);
    end
end
out=table(N,Nt,ttRelRes,ttIter,ttCpu,ttTb,ttMem,baseRelRes,baseIter, ...
    baseCpu,baseTb,baseMem,baseStatus,speedup);
out.Properties.VariableNames={'N','Nt','tt_relres','tt_iter', ...
    'tt_cpu_seconds','tt_step_b_seconds','tt_mem_b_gib',[baselinePrefix '_relres'], ...
    [baselinePrefix '_iter'],[baselinePrefix '_cpu_seconds'], ...
    [baselinePrefix '_step_b_seconds'],[baselinePrefix '_mem_b_gib'],[baselinePrefix '_status'], ...
    ['speedup_' baselinePrefix '_over_tt']};
out=append_tt_rank_statistics(out,rankRows);
end

function r=one(s,kind,N,Nt,outer,step)
use=s.problem_kind==string(kind) & s.N==N & s.Nt==Nt & ...
    s.outer_solver==string(outer) & s.step_solver==string(step);
% Select the Q4 baseline medium for the E3 grid comparison.
if strcmp(kind,'E3_variable_medium') && ...
        ismember('medium_case',s.Properties.VariableNames)
    use=use & upper(s.medium_case)=="Q4";
end
r=s(use,:);
if height(r)~=1
    error('CODE3:DirectSelection', ...
        'Expected one row for %s (%d,%d) %s/%s; found %d.', ...
        kind,N,Nt,outer,step,height(r));
end
end

function value=memory_gib(summaryRow,raw)
use=raw.case_id==summaryRow.case_id & ...
    raw.repeat_id==summaryRow.representative_repeat_id;
r=raw(use,:);
if height(r)~=1
    error('CODE3:DirectMemorySelection', ...
        'Expected one representative memory row for %s; found %d.', ...
        summaryRow.case_id,height(r));
end
value=(r.preconditioner_persistent_bytes+r.step_b_additional_peak_bytes)/2^30;
end

function require_raw_memory_schema(raw)
required={'case_id','repeat_id','preconditioner_persistent_bytes', ...
    'step_b_additional_peak_bytes'};
missing=setdiff(required,raw.Properties.VariableNames);
if ~isempty(missing)
    error('CODE3:DirectRawSchema','Missing raw-run columns: %s', ...
        strjoin(missing,', '));
end
end

function require_success(r)
if ~is_success(r.status)
    error('CODE3:DirectMethodFailure','Required method %s has status %s.', ...
        r.step_solver,r.status);
end
end

function tf=is_success(status)
tf=ismember(string(status),["converged","happy_breakdown", ...
    "initial_residual_zero","exact_zero_residual"]);
end

function same_problem_protocol(a,b)
tol=100*eps(max([1,abs(a.alpha),abs(b.alpha),abs(a.eta_target),abs(b.eta_target)]));
if abs(a.alpha-b.alpha)>tol || abs(a.eta_target-b.eta_target)>tol || ...
        a.hardware_id~=b.hardware_id || ...
        a.suite_config_hash~=b.suite_config_hash
    error('CODE3:DirectPairProtocol','Paired rows do not share one protocol.');
end
end

function p=orders(e,h)
p=nan(size(e));
for k=2:numel(e), p(k)=log(e(k-1)/e(k))/log(h(k-1)/h(k)); end
end

function m=read_manifest(file)
if ~isfile(file), error('CODE3:MissingManifest','Missing %s.',file); end
m=jsondecode(fileread(file));
end

function write_json(file,value)
fid=fopen(file,'w','n','UTF-8');
if fid<0, error('CODE3:OutputManifest','Cannot write %s.',file); end
cleaner=onCleanup(@()fclose(fid));
fwrite(fid,jsonencode(value,'PrettyPrint',true),'char'); clear cleaner
end
