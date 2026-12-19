function [cases,counts]=build_medium_cases(cfg)
%BUILD_MEDIUM_CASES Controlled Q2/Q4/Q8 paper comparison registry.
% All cases use one common E3 grid and compare TT-AMEn with GMRES-ILUTP.

grid=cfg.paper.medium_scan_grid;
pool=build_comparison_cases('paper',cfg);
use=strcmp({pool.problem_kind},'E3_variable_medium') & ...
    [pool.N]==grid(1) & [pool.Nt]==grid(2) & ...
    ismember({pool.step_solver},cfg.paper.medium_methods);
base=pool(use);
if numel(base)~=numel(cfg.paper.medium_methods)
    error('CODE3:MediumBaseRegistry', ...
        'Expected one base E3 case per medium-study method.');
end

cases=repmat(base(1),0,1);
for q=1:numel(cfg.paper.medium_cases)
    medium=upper(cfg.paper.medium_cases{q});
    R=sscanf(medium,'Q%d');
    if ~isscalar(R) || ~ismember(R,[2,4,8])
        error('CODE3:MediumCase','Medium cases must be Q2, Q4, or Q8.');
    end
    for k=1:numel(base)
        c=base(k);
        c.medium_case=medium;
        c.medium_separation_terms=R;
        c.medium_inclusion_count=max(0,R-2);
        c.analysis_group='medium_study';
        c.analysis_tags={'comparison','medium_study'};
        c.shared_run_key=sprintf('E3_variable_medium_N%d_Nt%d_%s_fgmres_eta%s_%s', ...
            c.N,c.Nt,c.alpha_label, ...
            strrep(sprintf('%.0e',c.eta_target),'-','m'),medium);
        c.id=sprintf('%s_%s',c.shared_run_key,c.step_solver);
        cases(end+1)=c; %#ok<AGROW>
    end
end
cases=cases(:);
counts=repmat(cfg.comparison.repetitions,numel(cases),1);
if numel(cases)~=6 || numel(unique(string({cases.id})))~=6
    error('CODE3:MediumRegistry', ...
        'The medium registry must contain six unique method-medium cases.');
end
end
