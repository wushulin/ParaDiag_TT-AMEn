function outputDir=build_figure_6_1_output(diagnosticDir,outputDir)
%BUILD_FIGURE_6_1_OUTPUT Export E1 Richardson/FGMRES alpha_th bound curves.
arguments
    diagnosticDir (1,:) char
    outputDir (1,:) char = ''
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
cfg=paper_settings('paper');
manifest=read_manifest(fullfile(diagnosticDir,'run_manifest.json'));
if ~strcmp(manifest.status,'completed') || ...
        ~strcmp(manifest.collection,'revision_figure_6_1')
    error('CODE3:InvalidFigure61Run', ...
        'Expected a completed Figure 6.1 run.');
end
summary=readtable(fullfile(diagnosticDir,'comparison_summary.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
history=readtable(fullfile(diagnosticDir,'outer_history.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
required={'case_id','problem_kind','N','Nt','alpha', ...
    'outer_solver','step_solver','status','representative_repeat_id'};
missing=setdiff(required,summary.Properties.VariableNames);
if ~isempty(missing)
    error('CODE3:Figure61Schema','Missing summary columns: %s', ...
        strjoin(missing,', '));
end
use=summary.problem_kind=="E1_regular_constant" & summary.N==63 & ...
    summary.Nt==64 & summary.step_solver=="ttamen" & ...
    contains(summary.case_id,"_ath_") & ...
    ismember(summary.outer_solver,["richardson","fgmres"]);
s=summary(use,:);
if height(s)~=2 || numel(unique(s.alpha))~=1
    error('CODE3:Figure61Selection', ...
        'Expected exactly two E1 (63,64) cases with one common alpha_th.');
end
expected=cfg.alpha_delta*(64+2)^(-3/2);
if any(abs(s.alpha-expected)>100*eps(max(1,abs(expected))))
    error('CODE3:Figure61Alpha', ...
        'The selected diagnostic cases do not use the configured alpha_th.');
end
theory=make_theory_curves(s,history);
if any(~isfinite(theory.primary_bound)) || ...
        any(theory.outer_solver=="fgmres" & ~isfinite(theory.secondary_bound))
    error('CODE3:Figure61Bounds', ...
        'The alpha_th diagnostic did not produce finite theoretical bounds.');
end
if isempty(outputDir), outputDir=fullfile(root,'results','paper_tables'); end
if ~isfolder(outputDir), mkdir(outputDir); end
csvFile=fullfile(outputDir,'figure_6_1_residual_bounds.csv');
writetable(theory,csvFile);
figureDir=fullfile(root,'results','paper_figures');
[pdfFile,pngFile]=plot_figure_6_1(csvFile,figureDir);
outManifest=struct('schema_version',1,'created_at',char(datetime('now')), ...
    'source_directory',diagnosticDir, ...
    'source_collection',manifest.collection, ...
     ...
    'suite_config_hash',manifest.suite_config_hash, ...
    'problem','E1_regular_constant','grid',[63,64], ...
    'alpha_label','ath','alpha',expected, ...
    'data_files',{{csvFile}}, ...
    'figure_files',{{pdfFile,pngFile}});
write_json(fullfile(outputDir,'figure_6_1_output_manifest.json'),outManifest);
fprintf('Figure 6.1 paper data written to: %s\n',outputDir);
fprintf('Figure 6.1 paper figures written to: %s\n',figureDir);
end

function out=make_theory_curves(s,h)
rows=cell(2,1); solvers=["richardson","fgmres"];
for q=1:2
    solver=solvers(q);
    r=s(s.outer_solver==solver,:);
    if height(r)~=1 || ~is_success(r.status)
        error('CODE3:Figure61Method', ...
            'Figure 6.1 requires one successful %s case.',solver);
    end
    use=h.case_id==r.case_id & h.repeat_id==r.representative_repeat_id;
    part=sortrows(h(use,:),'iteration');
    n=height(part); actual=part.relative_residual;
    primary=nan(n,1); secondary=nan(n,1);
    if solver=="richardson"
        primary=column_or_nan(part,'qhat_product');
    else
        qhat=column_or_nan(part,'defect_bound_qhat');
        for k=1:n
            Q=max(qhat(1:k),[],'omitnan');
            if isfinite(Q) && Q>0 && Q<=0.5
                primary(k)=sqrt(Q^k/chebyshev_u(k,1/(2*Q)));
                secondary(k)=((1-sqrt(1-4*Q^2))/2)^(k/2);
            end
        end
    end
    rows{q}=table(repmat(solver,n,1),part.iteration,actual,primary,secondary, ...
        'VariableNames',{'outer_solver','iteration','actual_relative_residual', ...
        'primary_bound','secondary_bound'});
end
out=vertcat(rows{:});
end

function u=chebyshev_u(n,x)
if n==0, u=1; return; end
if n==1, u=2*x; return; end
u0=1; u1=2*x;
for k=2:n, u=2*x*u1-u0; u0=u1; u1=u; end
end

function x=column_or_nan(t,name)
if ismember(name,t.Properties.VariableNames), x=t.(name);
else, x=nan(height(t),1); end
end

function tf=is_success(status)
tf=ismember(string(status),["converged","happy_breakdown", ...
    "initial_residual_zero","exact_zero_residual"]);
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
