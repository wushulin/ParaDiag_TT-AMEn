function cases = build_cases(collection,cfg)
%BUILD_CASES Construct the solver and residual-bound experiment cases.

arguments
    collection (1,:) char {mustBeMember(collection,{'pilot','paper'})}
    cfg struct
end

if strcmp(collection,'pilot')
    cases = [make_practical_case('E1_regular_constant',7,8, ...
        'fgmres',cfg.eta_base,'pilot',cfg); ...
        make_case('E1_regular_constant',7,8,theory_alpha(8,cfg), ...
        'ath','richardson',cfg.eta_base,'pilot',cfg); ...
        make_practical_case('E2_lprism_impulse',7,8, ...
        'fgmres',cfg.eta_base,'pilot',cfg); ...
        make_practical_case('E3_variable_medium',8,8, ...
        'fgmres',cfg.eta_base,'pilot',cfg)];
    return;
end

cases = repmat(case_template(),0,1);

% FGMRES performance cases use the fixed alpha for each problem.
% Richardson checks the residual-propagation bound only on the four primary Example 1 grids.
for k = 1:size(cfg.paper.example1_grids,1)
    N = cfg.paper.example1_grids(k,1); Nt = cfg.paper.example1_grids(k,2);
    cases(end+1) = make_practical_case('E1_regular_constant',N,Nt, ...
        'fgmres',cfg.eta_base,'grid',cfg); %#ok<AGROW>
    cases(end+1) = make_case('E1_regular_constant',N,Nt, ...
        theory_alpha(Nt,cfg),'ath','richardson',cfg.eta_base, ...
        'richardson_bound',cfg); %#ok<AGROW>
end

N = cfg.paper.example1_scan_grid(1); Nt = cfg.paper.example1_scan_grid(2);
alphaValues = [0.1,0.01,theory_alpha(Nt,cfg),1e-6];
for k = 1:numel(alphaValues)
    if strcmp(cfg.alpha_scan_labels{k},'a0p01'), continue; end
    cases(end+1) = make_case('E1_regular_constant',N,Nt,alphaValues(k), ...
        cfg.alpha_scan_labels{k},'fgmres',cfg.eta_base,'alpha_scan',cfg); %#ok<AGROW>
end
for eta = cfg.eta_scan
    if eta == cfg.eta_base, continue; end
    cases(end+1) = make_practical_case('E1_regular_constant',N,Nt, ...
        'fgmres',eta,'eta_scan',cfg); %#ok<AGROW>
end

for k = 1:size(cfg.paper.example2_grids,1)
    N = cfg.paper.example2_grids(k,1); Nt = cfg.paper.example2_grids(k,2);
    cases(end+1) = make_practical_case('E2_lprism_impulse',N,Nt, ...
        'fgmres',cfg.eta_base,'grid',cfg); %#ok<AGROW>
end
for k = 1:size(cfg.paper.example3_grids,1)
    N = cfg.paper.example3_grids(k,1); Nt = cfg.paper.example3_grids(k,2);
    cases(end+1) = make_practical_case('E3_variable_medium',N,Nt, ...
        'fgmres',cfg.eta_base,'grid',cfg); %#ok<AGROW>
end

cases = cases(:);
if numel(cases) ~= 24 || numel(unique(string({cases.id}))) ~= 24
    error('TTAMEN:CaseRegistry','The formal case registry must contain exactly 24 distinct configurations.');
end
end

function c = make_practical_case(kind,N,Nt,outer,eta,group,cfg)
alpha=performance_alpha_for(kind,cfg);
c=make_case(kind,N,Nt,alpha,alpha_label_token(alpha),outer,eta,group,cfg);
end

function c = make_case(kind,N,Nt,alpha,alphaLabel,outer,eta,group,cfg)
c = case_template();
c.problem_kind = kind;
c.dimension = 3;
c.N = N; c.Nt = Nt; c.alpha = alpha;
c.alpha_label = alphaLabel;
c.outer_solver = outer;
c.step_solver = 'ttamen';
c.eta_target = eta;
c.analysis_group = group;
if strcmp(kind,'E3_variable_medium')
    c.medium_case='Q4'; c.medium_separation_terms=4;
    c.medium_inclusion_count=2;
end
budget = block_residual_budget(Nt,alpha,cfg);
c.chi_upper = budget.chi_upper;
c.kappa_V = budget.kappa_V;
c.eta_bound_limit = budget.eta_bound_limit;
c.bound_budget_valid = budget.valid && eta <= budget.eta_bound_limit;
c.shared_run_key = sprintf('%s_N%d_Nt%d_%s_%s_eta%s',kind,N,Nt, ...
    alphaLabel,outer,strrep(sprintf('%.0e',eta),'-','m'));
if strcmp(kind,'E3_variable_medium')
    c.shared_run_key=sprintf('%s_%s',c.shared_run_key,c.medium_case);
end
c.analysis_tags = {'theory'};
if strcmp(group,'grid') && strcmp(outer,'fgmres'), ...
        c.analysis_tags = {'comparison','practical_alpha'}; end
c.id = sprintf('%s_N%d_Nt%d_%s_%s_eta%s',kind,N,Nt,alphaLabel,outer, ...
    strrep(sprintf('%.0e',eta),'-','m'));
end

function alpha = theory_alpha(Nt,cfg)
alpha = cfg.alpha_delta*(Nt+2)^(-3/2);
end

function c = case_template()
c = struct('id','','problem_kind','','dimension',3,'N',0,'Nt',0, ...
    'alpha',NaN,'alpha_label','','outer_solver','','step_solver','ttamen', ...
    'eta_target',NaN,'analysis_group','','chi_upper',NaN,'kappa_V',NaN, ...
    'eta_bound_limit',NaN,'bound_budget_valid',false, ...
    'shared_run_key','','analysis_tags',{{}},'store_solution',false, ...
    'adaptive_q_target',NaN,'alpha_delta_candidate',NaN, ...
    'ilu_droptol',NaN,'medium_case','not_applicable', ...
    'medium_separation_terms',NaN,'medium_inclusion_count',NaN);
end
