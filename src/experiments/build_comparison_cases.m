function cases = build_comparison_cases(collection,cfg)
%BUILD_COMPARISON_CASES Construct the formal FGMRES Step-(b) comparison registry.
arguments
    collection (1,:) char {mustBeMember(collection,{'pilot','paper'})}
    cfg struct
end
if strcmp(collection,'pilot')
    kinds=fieldnames(cfg.comparison.pilot_grids);
    grids=cell(numel(kinds),1);
    for k=1:numel(kinds), grids{k}=cfg.comparison.pilot_grids.(kinds{k}); end
else
    kinds={'E1_regular_constant';'E2_lprism_impulse';'E3_variable_medium'};
    grids={cfg.paper.example1_grids;cfg.paper.example2_grids;cfg.paper.example3_grids};
end
cases=repmat(template(),0,1);
for p=1:numel(kinds)
    methods=cfg.step_solvers.comparison.(kinds{p});
    for k=1:size(grids{p},1)
        for q=1:numel(methods)
    % Iterative comparisons use the first three Example 3 grids (N<=48).
            if strcmp(methods{q},'sparse_iterative') && grids{p}(k,1)>48
                continue;
            end
            cases(end+1)=make_case(kinds{p},grids{p}(k,1),grids{p}(k,2),methods{q},cfg); %#ok<AGROW>
        end
    end
end
cases=cases(:);
if strcmp(collection,'paper') && ...
        (numel(cases)~=31 || numel(unique(string({cases.id})))~=31)
    error('CODE3:ComparisonRegistry','Comparison registry must contain 31 unique configurations.');
end
end

function c=make_case(kind,N,Nt,stepSolver,cfg)
c=template(); c.problem_kind=kind; c.N=N; c.Nt=Nt;
c.alpha=performance_alpha_for(kind,cfg);
c.alpha_label=alpha_label_token(c.alpha);
c.outer_solver='fgmres'; c.step_solver=stepSolver;
c.eta_target=cfg.eta_base; c.analysis_group='method_comparison';
if strcmp(stepSolver,'sparse_iterative')
    % Store the ILUTP drop tolerance in the case configuration.
    c.ilu_droptol=cfg.iterative.ilu_droptol;
end
if strcmp(kind,'E3_variable_medium')
    c.medium_case='Q4'; c.medium_separation_terms=4;
    c.medium_inclusion_count=2;
end
budget=block_residual_budget(Nt,c.alpha,cfg);
c.chi_upper=budget.chi_upper; c.kappa_V=budget.kappa_V;
c.eta_bound_limit=budget.eta_bound_limit;
c.bound_budget_valid=budget.valid && c.eta_target<=budget.eta_bound_limit;
c.shared_run_key=sprintf('%s_N%d_Nt%d_%s_fgmres_eta%s',kind,N,Nt, ...
    c.alpha_label, ...
    strrep(sprintf('%.0e',c.eta_target),'-','m'));
if strcmp(kind,'E3_variable_medium')
    c.shared_run_key=sprintf('%s_%s',c.shared_run_key,c.medium_case);
end
c.analysis_tags={'comparison','practical_alpha'};
c.id=sprintf('%s_%s',c.shared_run_key,stepSolver);
end

function c=template()
c=struct('id','','shared_run_key','','analysis_tags',{{}}, ...
    'problem_kind','','dimension',3,'N',0,'Nt',0,'alpha',NaN, ...
    'alpha_label','','outer_solver','fgmres','step_solver','', ...
    'eta_target',NaN,'analysis_group','method_comparison','chi_upper',NaN, ...
    'kappa_V',NaN,'eta_bound_limit',NaN,'bound_budget_valid',false, ...
    'store_solution',false,'adaptive_q_target',NaN, ...
    'alpha_delta_candidate',NaN,'ilu_droptol',NaN, ...
    'medium_case','not_applicable','medium_separation_terms',NaN, ...
    'medium_inclusion_count',NaN);
end
