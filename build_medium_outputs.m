function outputDir=build_medium_outputs(mediumDir,outputDir)
%BUILD_MEDIUM_OUTPUTS Export the controlled medium-complexity paper table.
arguments
    mediumDir (1,:) char
    outputDir (1,:) char = ''
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
cfg=paper_settings('paper');
manifest=jsondecode(fileread(fullfile(mediumDir,'run_manifest.json')));
validCollection=ismember(string(manifest.collection), ...
    ["revision_direct","revision_media","revision_q"]);
if ~strcmp(manifest.status,'completed') || ~validCollection
    error('CODE3:InvalidMediumRun', ...
        'Expected a completed Table 6.5 run.');
end

s=readtable(fullfile(mediumDir,'comparison_summary.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
raw=readtable(fullfile(mediumDir,'raw_runs.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
required={'medium_case','medium_separation_terms','coefficient_min', ...
    'coefficient_max','step_solver','status','time_median', ...
    'step_b_time_median','outer_iterations_representative', ...
    'final_true_relative_residual','tt_rank_max','hardware_id', ...
    'suite_config_hash','repetition_plan_complete', ...
    'case_id','representative_repeat_id'};
missing=setdiff(required,s.Properties.VariableNames);
if ~isempty(missing)
    error('CODE3:MediumSchema','Missing columns: %s.',strjoin(missing,', '));
end
if any(~s.repetition_plan_complete) || numel(unique(s.hardware_id))~=1 || ...
        numel(unique(s.suite_config_hash))~=1
    error('CODE3:MediumProtocol','Medium rows do not share one complete protocol.');
end
require_raw_memory_schema(raw);

n=numel(cfg.paper.medium_cases);
medium=strings(n,1); Q_kappa=nan(n,1); kappa_min=nan(n,1); kappa_max=nan(n,1);
tt_relres=nan(n,1); tt_iter=nan(n,1); tt_cpu_seconds=nan(n,1);
tt_step_b_seconds=nan(n,1); tt_rank_max=nan(n,1);
tt_mem_b_gib=nan(n,1);
gmres_relres=nan(n,1); gmres_iter=nan(n,1); gmres_cpu_seconds=nan(n,1);
gmres_step_b_seconds=nan(n,1); gmres_mem_b_gib=nan(n,1);
speedup_gmres_over_tt=nan(n,1);
rankRows=table();
for q=1:n
    medium(q)=upper(cfg.paper.medium_cases{q});
    grid=cfg.paper.medium_scan_grid;
    tt=one(s,medium(q),'ttamen',grid); 
    gm=one(s,medium(q),'sparse_iterative',grid);
    require_success(tt); require_success(gm);
    Q_kappa(q)=tt.medium_separation_terms;
    kappa_min(q)=tt.coefficient_min; kappa_max(q)=tt.coefficient_max;
    tt_relres(q)=tt.final_true_relative_residual;
    tt_iter(q)=tt.outer_iterations_representative;
    tt_cpu_seconds(q)=tt.time_median; tt_step_b_seconds(q)=tt.step_b_time_median;
    tt_rank_max(q)=tt.tt_rank_max;
    rankRows=[rankRows;tt]; %#ok<AGROW>
    tt_mem_b_gib(q)=memory_gib(tt,raw);
    gmres_relres(q)=gm.final_true_relative_residual;
    gmres_iter(q)=gm.outer_iterations_representative;
    gmres_cpu_seconds(q)=gm.time_median;
    gmres_step_b_seconds(q)=gm.step_b_time_median;
    gmres_mem_b_gib(q)=memory_gib(gm,raw);
    speedup_gmres_over_tt(q)=gmres_cpu_seconds(q)/tt_cpu_seconds(q);
end
out=table(medium,Q_kappa,kappa_min,kappa_max,tt_relres,tt_iter, ...
    tt_cpu_seconds,tt_step_b_seconds,tt_mem_b_gib,tt_rank_max,gmres_relres,gmres_iter, ...
    gmres_cpu_seconds,gmres_step_b_seconds,gmres_mem_b_gib,speedup_gmres_over_tt);
out=append_tt_rank_statistics(out,rankRows);
if isempty(outputDir), outputDir=fullfile(root,'results','paper_tables'); end
if ~isfolder(outputDir), mkdir(outputDir); end
writetable(out,fullfile(outputDir,'table_6_5_medium_ttamen_vs_gmres_ilutp.csv'));
meta=struct('schema_version',1,'source_directory',mediumDir, ...
    'source_collection',manifest.collection, ...
    'purpose',['controlled medium study; coefficient range, grid, source, ', ...
    'receivers, solver parameters, and timing protocol are fixed'], ...
    'speedup_definition','GMRES-ILUTP median wall-clock time / TT-AMEn median wall-clock time', ...
    'coefficient_rank_note','Q_kappa is nominal coefficient separation terms, not compressed MPO rank', ...
    'files',{{'table_6_5_medium_ttamen_vs_gmres_ilutp.csv'}});
fid=fopen(fullfile(outputDir,'medium_output_manifest.json'),'w','n','UTF-8');
fwrite(fid,jsonencode(meta,'PrettyPrint',true),'char'); fclose(fid);
fprintf('Medium-study paper data written to: %s\n',outputDir);
end

function r=one(s,medium,method,grid)
use=upper(s.medium_case)==upper(string(medium)) & ...
    s.step_solver==string(method) & s.N==grid(1) & s.Nt==grid(2);
r=s(use,:);
if height(r)~=1, error('CODE3:MediumSelection','Expected one %s/%s row.',medium,method); end
end
function require_success(r)
if ~ismember(r.status,["converged","happy_breakdown", ...
        "initial_residual_zero","exact_zero_residual"])
    error('CODE3:MediumFailure','%s/%s failed with %s.', ...
        r.medium_case,r.step_solver,r.status);
end
end

function value=memory_gib(summaryRow,raw)
use=raw.case_id==summaryRow.case_id & ...
    raw.repeat_id==summaryRow.representative_repeat_id;
r=raw(use,:);
if height(r)~=1
    error('CODE3:MediumMemorySelection', ...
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
    error('CODE3:MediumRawSchema','Missing raw-run columns: %s', ...
        strjoin(missing,', '));
end
end
