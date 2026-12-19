function data = algebraic_tests(cfg)
%ALGEBRAIC_TESTS Check system assembly, block solvers, residual bounds, and experiment settings.

checks = {
    'fgmres_optional_block_capture',@() check_optional_block_capture(cfg);
    'basic_wave_initial_data_and_rhs',@() check_basic_wave_rhs(cfg);
    'backslash_preconditioner_explicit_equivalence',@() check_backslash_preconditioner(cfg);
    'spatial_tt_spectra_known_tensor',@() check_spatial_tt_spectra(cfg);
    'all_at_once_matrix_free',@() check_all_at_once(cfg);
    'manufactured_rhs_second_order',@() check_manufactured_rhs(cfg);
    'variable_flux_mpo',@() check_variable_mpo(cfg);
    'variable_flux_spd',@() check_variable_spd(cfg);
    'medium_family_normalization',@() check_medium_family(cfg);
    'medium_family_mpo_action',@() check_medium_family_mpo(cfg);
    'rounded_mpo_hermitian_defect',@() check_rounded_mpo_hermitian(cfg);
    'time_transform_inverse_and_pairing',@() check_time_transform(cfg);
    'explicit_fourier_and_preconditioner',@() check_explicit_fourier_preconditioner(cfg);
    'lprism_embedded_mpo',@() check_lprism_mpo(cfg);
    'lprism_active_node_count',@() check_lprism_active_count(cfg);
    'lprism_manual_stencil_equivalence',@() check_lprism_manual_stencil(cfg);
    'lprism_restriction_identity',@() check_lprism_restriction(cfg);
    'lprism_rhs_dimensions',@() check_lprism_rhs(cfg);
    'original_block_residual',@() check_true_residual(cfg);
    'original_block_certificate_api',@() check_original_certificate(cfg);
    'dst_matches_sparse_direct',@() check_dst_direct(cfg);
    'classical_backends_original_residual',@() check_classical_backends(cfg);
    'sparse_direct_resource_metadata',@() check_direct_resource_metadata(cfg);
    'sparse_direct_lazy_cache_state',@() check_lazy_cache_state(cfg);
    'sparse_iterative_original_residual',@() check_sparse_iterative(cfg);
    'gmres_iteration_metadata',@() check_gmres_iteration_metadata();
    'shared_factor_cache_budget',@() check_shared_factor_cache_budget(cfg);
    'tt_rank_distribution_and_application_storage',@() check_tt_statistics();
    'compact_rank_statistics_export',@() check_compact_rank_export();
    'zero_block_rhs_guard',@() check_zero_block_rhs(cfg);
    'unsupported_backend_has_no_fallback',@() check_no_fallback(cfg);
    'unknown_backend_is_rejected',@() check_unknown_backend(cfg);
    'shared_run_hash_contract',@() check_shared_hash(cfg);
    'single_defect_identity',@() check_single_defect_identity(cfg);
    'computable_defect_bound',@() check_computable_bound();
    'alpha_bound_interval',@() check_alpha_interval();
    'fgmres_defect_bound_history',@() check_fgmres_bound_history(cfg);
    'richardson_step_and_product_bounds',@() check_richardson_bounds(cfg);
    'zero_right_hand_side',@() check_zero_right_hand_side(cfg);
    'memory_metric_schema',@() check_memory_metric_schema();
    'frozen_memory_budget_no_double_reserve',@() check_frozen_memory_budget(cfg);
    'partial_cache_transient_memory',@() check_partial_cache_transient_memory(cfg);
    'backend_warmup_plan',@() check_backend_warmup_plan(cfg);
    'case_registry_and_tolerances',@() check_registry(cfg);
    'parameter_study_protocol',@() check_parameter_study_protocol()};
rows = repmat(struct('test',"",'error',Inf,'tolerance',0,'passed',false, ...
    'message',"not_run"),size(checks,1),1);
for k = 1:size(checks,1)
    rows(k).test = string(checks{k,1});
    try
        [err,tol] = checks{k,2}();
        rows(k).error = err; rows(k).tolerance = tol;
        rows(k).passed = isfinite(err) && err <= tol;
        if rows(k).passed, rows(k).message="ok"; else, rows(k).message="tolerance_failed"; end
    catch exception
        rows(k).message = string([exception.identifier ':' exception.message]);
    end
end
data = struct2table(rows);
end

function [err,tol]=check_compact_rank_export()
source=table([25;48],[2;4],[4;12],[22;46],[0;.25], ...
    'VariableNames',{'tt_rank_max','tt_rank_min','tt_rank_median', ...
    'tt_rank_p90','tt_rank_full_fraction'});
compact=table([63;48],source.tt_rank_max,[1;2], ...
    'VariableNames',{'N','tt_rank_max','time'});
out=append_tt_rank_statistics(compact,source);
expected={'N','tt_rank_max','tt_rank_min','tt_rank_median','tt_rank_p90', ...
    'tt_rank_full_fraction','time'};
historical=append_tt_rank_statistics(compact,source(:,{'tt_rank_max'}));
valid=isequal(out.Properties.VariableNames,expected) && ...
    isequal(out.tt_rank_median,[4;12]) && ...
    isequal(out.tt_rank_full_fraction,[0;.25]) && ...
    all(isnan(historical.tt_rank_median)) && ...
    isequal(historical.tt_rank_max,[25;48]);
err=double(~valid); tol=0;
end

function [err,tol]=check_frozen_memory_budget(cfg)
% Test the memory budget with an array limit below the physical-memory reserve.
probe=struct('available_bytes',2*1024^3,'max_array_bytes',2*1024^3, ...
    'physical_available_bytes',12*1024^3);
frozen=freeze_memory_budget(cfg,probe);
expected=cfg.resource.available_memory_fraction*2*1024^3;
valid=frozen.resource.available_memory_override_bytes==expected && ...
    frozen.classical.available_memory_override_bytes==expected && ...
    frozen.iterative.available_memory_override_bytes==expected && ...
    frozen.resource.memory_snapshot_physical_available_bytes==12*1024^3;
err=double(~valid); tol=0;
end

function [err,tol]=check_backend_warmup_plan(cfg)
cases=repmat(struct('step_solver','','N',0,'Nt',0,'id','', ...
    'case_random_seed',NaN),4,1);
cases(1)=struct('step_solver','ttamen','N',31,'Nt',32,'id','tt-large', ...
    'case_random_seed',NaN);
cases(2)=struct('step_solver','dst','N',31,'Nt',32,'id','dst-large', ...
    'case_random_seed',NaN);
cases(3)=struct('step_solver','ttamen','N',15,'Nt',16,'id','tt-small', ...
    'case_random_seed',NaN);
cases(4)=struct('step_solver','dst','N',15,'Nt',16,'id','dst-small', ...
    'case_random_seed',NaN);
plan=build_backend_warmup_plan(cases,cfg,true);
disabled=build_backend_warmup_plan(cases,cfg,false);
selected=arrayfun(@(p)string(p.case_spec.id),plan);
valid=numel(plan)==2 && isempty(disabled) && ...
    isequal(selected(:),["tt-small";"dst-small"]) && ...
    all(arrayfun(@(p)p.case_spec.case_random_seed==cfg.warmup_random_seed,plan));
err=double(~valid); tol=0;
end

function [err,tol]=check_original_certificate(cfg)
p=make_problem_example1(4,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic); g=randn(p.Ns,1)+1i*randn(p.Ns,1);
n=2; A=p.time.a(n)*speye(p.Ns)+p.time.b(n)*p.H; w=A\g;
cert=check_original_block(g,w,p,n,opts.preconditioner,norm(g));
wrongScale=check_original_block(g,w,p,n,opts.preconditioner,2*norm(g));
zeroReject=check_original_block(zeros(size(g)),ones(size(g)),p,n, ...
    opts.preconditioner,realmin);
valid=wrongScale.acceptance_scale==norm(g) && ...
    ~wrongScale.rhs_scale_matches_norm && ~zeroReject.accepted && ...
    isinf(zeroReject.relative_residual);
err=max([cert.eta_original_block-opts.preconditioner.block_tol, ...
    norm(cert.residual_vector-(g-A*w))/max(norm(g),realmin),double(~valid)]);
tol=1e-13;
end

function [err,tol] = check_all_at_once(cfg)
p = make_problem_example1(4,5,1e-3,cfg);
u = randn(p.Ns*p.Nt,1);
K = build_explicit_all_at_once(p);
err = norm(apply_all_at_once(u,p)-K*u)/norm(K*u); tol = 3e-13;
end

function [err,tol] = check_manufactured_rhs(cfg)
p1 = make_problem_example1(7,8,0.1*(8+2)^(-3/2),cfg);
p2 = make_problem_example1(15,16,0.1*(16+2)^(-3/2),cfg);
d1 = build_rhs(p1); d2 = build_rhs(p2);
r1 = norm(apply_all_at_once(d1.exact_solution,p1)-d1.b)/sqrt(numel(d1.b));
r2 = norm(apply_all_at_once(d2.exact_solution,p2)-d2.b)/sqrt(numel(d2.b));
ratio = r1/r2;
err = max(0,2.5-ratio); tol = 0;
end

function [err,tol] = check_variable_mpo(cfg)
p = make_problem_example3(4,4,1e-3,cfg);
opts = small_options(p,cfg);
[H,d] = build_spatial_mpo(p,opts.preconditioner);
Hm = reshape(full(H),p.Ns,p.Ns);
err = max(norm(Hm-p.H,'fro')/norm(p.H,'fro'),double(d.compressed_rank>20));
tol = 2e-11;
end

function [err,tol] = check_variable_spd(cfg)
p = make_problem_example3(4,4,1e-3,cfg);
lambdaMin = min(eig(full(p.H)));
symmetry = norm(p.H-p.H','fro')/norm(p.H,'fro');
err = max([symmetry,max(0,-lambdaMin), ...
    max(0,0.75-min(p.coefficient_values(:)))]); tol = 1e-11;
end

function [err,tol]=check_medium_family(cfg)
labels={'Q2','Q4','Q8'}; ranks=[2,4,8]; mins=nan(3,1); maxs=nan(3,1);
valid=true;
for q=1:3
    spec=struct('medium_case',labels{q});
    p=make_problem_example3(5,4,1e-3,spec);
    mins(q)=p.coefficient_reference_min; maxs(q)=p.coefficient_reference_max;
    lambdaMin=min(eig(full(p.H)));
    valid=valid && p.coefficient_separation_terms==ranks(q) && ...
        strcmp(p.medium_case,labels{q}) && ...
        p.coefficient_min>0.5 && lambdaMin>0 && ...
        norm(p.H-p.H','fro')/norm(p.H,'fro')<1e-12;
end
rangeError=max([max(abs(mins-mins(2))),max(abs(maxs-maxs(2)))]);
err=max(rangeError,double(~valid)); tol=5e-13;
end

function [err,tol]=check_medium_family_mpo(cfg)
labels={'Q2','Q4','Q8'}; err=0;
for q=1:numel(labels)
    p=make_problem_example3(4,4,1e-3,struct('medium_case',labels{q}));
    opts=small_options(p,cfg); [H,~]=build_spatial_mpo(p,opts.preconditioner);
    Hm=reshape(full(H),p.Ns,p.Ns);
    err=max(err,norm(Hm-p.H,'fro')/norm(p.H,'fro'));
end
tol=3e-11;
end

function [err,tol] = check_rounded_mpo_hermitian(cfg)
p = make_problem_example2(5,4,1e-3,cfg);
opts = small_options(p,cfg);
[~,d] = build_spatial_mpo(p,opts.preconditioner);
err = max(d.hermitian_defect,max(0,-d.pd_margin_lower_bound));
tol = 5e-12;
end

function [err,tol] = check_time_transform(cfg)
% Test time-transform inversion and conjugate pairing for real inputs.
p = make_problem_example1(4,8,0.1*(8+2)^(-3/2),cfg);
X = reshape(sin((1:p.Ns*p.Nt)'*sqrt(7)),p.Ns,p.Nt);
G = time_transform(X,p,'to_blocks');
reconstructed = time_transform(G,p,'from_blocks');
% The transform composition satisfies from_blocks(to_blocks(X)) = tau^2*X.
inverseError = norm(reconstructed(:)-p.tau^2*X(:))/norm(X(:));
pairError = 0;
for j = 2:p.Nt
    mate = p.Nt-j+2;
    pairError = max(pairError,norm(G(:,j)-conj(G(:,mate)))/max(norm(G(:,j)),eps));
end
err = max(inverseError,pairError); tol = 5e-12;
end

function [err,tol] = check_explicit_fourier_preconditioner(cfg)
% Compare the time transforms and preconditioner with explicit reference matrices.
p = make_problem_example1(3,5,0.07,cfg);
Nt = p.Nt; Ns = p.Ns;
indices = (0:Nt-1)';
F = exp(2*pi*1i*(indices*indices.')/Nt)/sqrt(Nt);
Gamma = diag(p.alpha.^((0:Nt-1)/Nt));
V = Gamma\F';
Vinv = F*Gamma;

sample = (1:Ns*Nt)';
S = reshape(sin(sample*sqrt(7))+1i*cos(sample*sqrt(11)),Ns,Nt);
W = reshape(cos(sample*sqrt(5))+1i*sin(sample*sqrt(13)),Ns,Nt);

Gfft = time_transform(S,p,'to_blocks');
Gexplicit = reshape(p.tau^2*kron(Vinv,speye(Ns))*S(:),Ns,Nt);
Zfft = time_transform(W,p,'from_blocks');
Zexplicit = reshape(kron(V,speye(Ns))*W(:),Ns,Nt);

DW = zeros(size(W),'like',W);
for n = 1:Nt
    DW(:,n) = p.time.a(n)*W(:,n)+p.time.b(n)*(p.H*W(:,n));
end
PzFft = time_transform(DW,p,'from_blocks')/p.tau^2;

Salpha = sparse(Nt,Nt);
Salpha(2:Nt,1:Nt-1) = speye(Nt-1);
Salpha(1,Nt) = p.alpha;
C2 = Salpha;
C1 = speye(Nt)+Salpha^2;
Pexplicit = (kron(C1,p.L)-2*kron(C2,speye(Ns)))/p.tau^2;
PzExplicit = Pexplicit*Zexplicit(:);

stepAError = norm(Gfft(:)-Gexplicit(:))/norm(Gexplicit(:));
stepCError = norm(Zfft(:)-Zexplicit(:))/norm(Zexplicit(:));
preconditionerError = norm(PzFft(:)-PzExplicit)/norm(PzExplicit);
inverseError = norm(V*Vinv-speye(Nt),'fro');
err = max([stepAError,stepCError,preconditionerError,inverseError]);
tol = 5e-12;
end

function [err,tol] = check_lprism_mpo(cfg)
p = make_problem_example2(5,4,1e-3,cfg);
opts = small_options(p,cfg);
[H,~] = build_spatial_mpo(p,opts.preconditioner);
Hm = reshape(full(H),prod(p.modes),prod(p.modes));
err = norm(Hm-p.H_embedded,'fro')/norm(p.H_embedded,'fro'); tol = 5e-11;
end

function [err,tol] = check_lprism_active_count(cfg)
p = make_problem_example2(5,4,1e-3,cfg);
expected=p.N^3-p.N*((p.N+1)/2)^2;
err = max(abs(p.N_active-expected),abs(p.cut_coordinate-.5)); tol = 10*eps;
end

function [err,tol] = check_lprism_manual_stencil(cfg)
p=make_problem_example2(5,4,1e-3,cfg);
active=find(p.active_indicator); map=zeros(p.N_tensor,1); map(active)=1:numel(active);
[ix,iy,iz]=ind2sub([p.N,p.N,p.N],active);
I=(1:numel(active))'; J=I; V=repmat(6/p.h^2,numel(active),1);
directions=[1,0,0;-1,0,0;0,1,0;0,-1,0;0,0,1;0,0,-1];
for d=1:6
    x=ix+directions(d,1); y=iy+directions(d,2); z=iz+directions(d,3);
    inside=x>=1 & x<=p.N & y>=1 & y<=p.N & z>=1 & z<=p.N;
    linear=zeros(size(x)); linear(inside)=sub2ind([p.N,p.N,p.N],x(inside),y(inside),z(inside));
    mapped=zeros(size(linear)); mapped(inside)=map(linear(inside));
    neighbor=inside & mapped>0;
    I=[I;find(neighbor)]; J=[J;map(linear(neighbor))]; %#ok<AGROW>
    V=[V;repmat(-1/p.h^2,nnz(neighbor),1)]; %#ok<AGROW>
end
manual=sparse(I,J,V,p.N_active,p.N_active);
err=norm(manual-p.H,'fro')/norm(p.H,'fro'); tol=5e-14;
end

function [err,tol] = check_lprism_restriction(cfg)
p = make_problem_example2(5,4,1e-3,cfg);
restricted = p.restriction*p.H_embedded*p.embedding;
matrixError = norm(restricted-p.H,'fro')/norm(p.H,'fro');
x = sin((1:p.N_active)'*sqrt(2));
actionError = norm(p.H*x-p.restriction*p.H_embedded*p.embedding*x)/norm(p.H*x);
err = max(matrixError,actionError); tol = 5e-13;
end

function [err,tol] = check_lprism_rhs(cfg)
% Check the L-shaped right-hand side on the active nodes.
p = make_problem_example2(5,4,1e-3,cfg);
d = build_rhs(p);
valid = isequal(size(d.forcing),[p.Ns,p.Nt]) && numel(d.b)==p.Ns*p.Nt && ...
    isempty(d.exact_solution) && ~d.has_exact_solution;
err = double(~valid); tol = 0;
end

function [err,tol] = check_true_residual(cfg)
c = build_cases('pilot',cfg); c = c(1);
c.N=4; c.Nt=4; c.alpha=1e-3; c.eta_target=1e-4;
p = make_problem(c,cfg); opts = solver_options(c,cfg,tic);
[state,~] = prepare_step_solver(p,'ttamen',opts.preconditioner);
if ~state.success, error('TTAMEN:SelftestSetup','TT-AMEn setup failed.'); end
s = randn(p.Ns*p.Nt,1);
[z,meta] = apply_preconditioner(s,p,state,opts.preconditioner);
G = time_transform(reshape(s,p.Ns,p.Nt),p,'to_blocks');
W = time_transform(reshape(z,p.Ns,p.Nt),p,'to_blocks')/p.tau^2;
R = zeros(size(G));
for n=1:p.Nt
    R(:,n)=G(:,n)-(p.time.a(n)*W(:,n)+p.time.b(n)*(p.H*W(:,n)));
end
err = abs(meta.eta_blk-norm(R(:))/norm(G(:))); tol = 2e-10;
end

function [err,tol]=check_dst_direct(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
c.N=5; c.Nt=4; opts=solver_options(c,cfg,tic); g=randn(p.Ns,1)+1i*randn(p.Ns,1);
[dst,~]=prepare_step_solver(p,'dst',opts.preconditioner);
[direct,~]=prepare_step_solver(p,'sparse_direct',opts.preconditioner);
[wd,md]=solve_step_block(g,2,p,dst,opts.preconditioner,norm(g));
[wl,ml]=solve_step_block(g,2,p,direct,opts.preconditioner,norm(g));
required={'hermitian_defect','pd_margin_lower_bound'};
schemaOk=all(isfield(dst.operator_diagnostics,required)) && ...
    all(isfield(direct.operator_diagnostics,required));
err=max([norm(wd-wl)/norm(wl),double(~md.success || ~ml.success), ...
    double(~schemaOk)]); tol=2e-11;
end

function [err,tol]=check_classical_backends(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
c.N=5; c.Nt=4; opts=solver_options(c,cfg,tic); g=randn(p.Ns,1);
state=prepare_step_solver(p,'sparse_direct',opts.preconditioner);
[~,meta]=solve_step_block(g,1,p,state,opts.preconditioner,norm(g));
err=max(meta.eta_original_block-opts.preconditioner.block_tol,double(~meta.success));
tol=0;
end

function [err,tol]=check_direct_resource_metadata(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic);
limits=opts.preconditioner.classical;
limits.available_memory_override_bytes=2*1024^3;
limits.lu_symbolic_fill_safety=1e7;
opts.preconditioner.classical=limits;
[lu,luMeta]=prepare_step_solver(p,'sparse_direct',opts.preconditioner);
skipped=~lu.success && startsWith(lu.reason,'resource_skipped');
numbers=isfinite(luMeta.estimated_single_factor_bytes) && ...
    isfinite(luMeta.admissible_single_factor_bytes);
streamOpts=opts.preconditioner;
streamOpts.classical.factor_cache_memory_fraction=1e-12;
[streamed,~]=prepare_step_solver(p,'sparse_direct',streamOpts);
err=double(~(skipped && numbers && strcmp(streamed.factor_policy,'streamed'))); tol=0;
end

function [err,tol]=check_lazy_cache_state(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic);
opts.preconditioner.classical.available_memory_override_bytes=2*1024^3;
[state,~]=prepare_step_solver(p,'sparse_direct',opts.preconditioner);
g=randn(p.Ns,1)+1i*randn(p.Ns,1);
[~,m1,state]=solve_step_block(g,1,p,state,opts.preconditioner,norm(g));
[~,m2,state]=solve_step_block(g,1,p,state,opts.preconditioner,norm(g));
valid=m1.success && m2.success && strcmp(m1.factor_policy,'cached_new') && ...
    strcmp(m2.factor_policy,'cached_hit') && state.cached_factor_count==1 && ...
    state.actual_persistent_factor_bytes>0;
err=double(~valid); tol=0;
end

function [err,tol]=check_sparse_iterative(cfg)
p=make_problem_example3(4,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
c.N=4; c.Nt=4; c.step_solver='sparse_iterative';
opts=solver_options(c,cfg,tic);
[state,~]=prepare_step_solver(p,'sparse_iterative',opts.preconditioner);
g=randn(p.Ns,1)+1i*randn(p.Ns,1);
warningId='MATLAB:gmres:tooSmallTolerance';
priorWarning=warning('query',warningId);
warning('on',warningId);
warningRestore=onCleanup(@() warning(priorWarning.state,warningId));
[~,meta,state]=solve_step_block(g,2,p,state,opts.preconditioner,norm(g));
warningAfter=warning('query',warningId);
valid=meta.success && meta.eta_original_block<=opts.preconditioner.block_tol && ...
    isfinite(meta.backend_iterations) && ...
    meta.backend_iterations==meta.gmres_work_iterations && ...
    meta.gmres_resvec_length==meta.gmres_work_iterations+1 && ...
    isnan(meta.internal_relative_residual) && ...
    meta.block_total_time>=meta.candidate_solve_time && ...
    meta.block_total_time>=meta.residual_check_time && state.cached_factor_count==1 && ...
    strcmp(warningAfter.state,'on');
clear warningRestore
err=double(~valid); tol=0;
end

function [err,tol]=check_gmres_iteration_metadata()
a=gmres_iteration_metadata([7,3],3,zeros(22,1));
b=gmres_iteration_metadata([10,3],3,zeros(31,1));
z=gmres_iteration_metadata([0,0],3,1);
valid=a.solution_iteration==21 && a.work_iterations==21 && ...
    b.solution_iteration==30 && b.work_iterations==30 && ...
    z.solution_iteration==0 && z.work_iterations==0;
err=double(~valid); tol=0;
end

function [err,tol]=check_shared_factor_cache_budget(cfg)
lu=cfg.classical; ilu=cfg.iterative;
lu.available_memory_override_bytes=1000;
ilu.available_memory_override_bytes=1000;
a=factor_cache_budget(lu); b=factor_cache_budget(ilu);
valid=a.admissible_single_factor_bytes==250 && ...
    a.admissible_cache_bytes==500 && ...
    isequal(a,b);
err=double(~valid); tol=0;
end

function [err,tol]=check_tt_statistics()
outer_iteration=[ones(6,1);2*ones(6,1)];
success=true(12,1);
accepted_rank=[8;2;2;2;2;2;4;3;3;3;3;3];
accepted_solution_storage=[80;20;20;20;20;20;40;30;30;30;30;30];
b=table(outer_iteration,success,accepted_rank,accepted_solution_storage);
d=tt_block_statistics(b,8,512,384);
valid=d.rank_max==8 && d.rank_median==3 && d.rank_p90<8 && ...
    abs(d.rank_full_fraction-1/12)<eps && ...
    d.application_storage_peak_entries==190 && ...
    d.application_storage_median_entries==185 && ...
    all(d.application_compression_bg>d.application_compression_active);
err=double(~valid); tol=0;
end

function [err,tol]=check_zero_block_rhs(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
c.N=5; c.Nt=4; opts=solver_options(c,cfg,tic);
[state,~]=prepare_step_solver(p,'dst',opts.preconditioner);
[z,meta]=apply_preconditioner(zeros(p.N_all_at_once,1),p,state,opts.preconditioner);
valid=meta.success && all(strcmp({meta.blocks.reason},'zero_rhs')) && ...
    all([meta.blocks.res_original_block]==0) && norm(z)==0;
err=double(~valid); tol=0;
end

function [err,tol]=check_no_fallback(cfg)
p=make_problem_example2(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic);
[state,~]=prepare_step_solver(p,'dst',opts.preconditioner);
err=double(state.success || ~strcmp(state.reason,'unsupported_solver_problem_pair') || ...
    ~strcmp(state.solver,'dst')); tol=0;
end

function [err,tol]=check_unknown_backend(cfg)
p=make_problem_example1(4,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic); state=struct('solver','unknown_backend');
try
    solve_step_block(ones(p.Ns,1),1,p,state,opts.preconditioner,1);
    rejected=false;
catch ME
    rejected=strcmp(ME.identifier,'CODE3:UnsupportedStepSolver');
end
err=double(~rejected); tol=0;
end

function [err,tol]=check_shared_hash(cfg)
theory=build_cases('pilot',cfg); comparison=build_comparison_cases('pilot',cfg);
t=theory(strcmp({theory.problem_kind},'E1_regular_constant') & ...
    strcmp({theory.outer_solver},'fgmres'));
c=comparison(strcmp({comparison.problem_kind},'E1_regular_constant') & ...
    strcmp({comparison.step_solver},'ttamen'));
same=strcmp(case_run_hash(t,cfg,1),case_run_hash(c,cfg,1));
differentRepeat=~strcmp(case_run_hash(c,cfg,1),case_run_hash(c,cfg,2));
c.step_solver='dst'; differentMethod=~strcmp(case_run_hash(t,cfg,1),case_run_hash(c,cfg,1));
cfgOtherSeed=cfg; cfgOtherSeed.random_seed=cfg.random_seed+1;
differentSeed=~strcmp(case_run_hash(t,cfg,1),case_run_hash(t,cfgOtherSeed,1));
differentScientificSeed=~strcmp(scientific_config_hash(cfg), ...
    scientific_config_hash(cfgOtherSeed));
e3=comparison(strcmp({comparison.problem_kind},'E3_variable_medium') & ...
    strcmp({comparison.step_solver},'ttamen'));
low=e3; low.medium_case='Q2'; low.medium_separation_terms=2;
high=e3; high.medium_case='Q8'; high.medium_separation_terms=8;
differentMedium=~strcmp(case_run_hash(low,cfg,1),case_run_hash(high,cfg,1));
err=double(~(same && differentRepeat && differentMethod && differentSeed && ...
    differentScientificSeed && differentMedium)); tol=0;
end

function [err,tol] = check_single_defect_identity(cfg)
p = make_problem_example1(4,5,1e-3,cfg);
s = sin((1:p.N_all_at_once)'*sqrt(3));
S = reshape(s,p.Ns,p.Nt);
G = time_transform(S,p,'to_blocks');
W = reshape(cos((1:p.N_all_at_once)'*sqrt(5)),p.Ns,p.Nt);
DW = zeros(size(W),'like',W);
for n = 1:p.Nt
    DW(:,n) = p.time.a(n)*W(:,n)+p.time.b(n)*(p.H*W(:,n));
end
z = time_transform(W,p,'from_blocks'); z = z(:);
Pz = time_transform(DW,p,'from_blocks')/p.tau^2; Pz = Pz(:);
rho = G-DW;
transportedRho = time_transform(rho,p,'from_blocks')/p.tau^2;
left = s-apply_all_at_once(z,p);
right = (Pz-apply_all_at_once(z,p))+transportedRho(:);
err = norm(left-right)/max([norm(left),norm(right),eps]); tol = 5e-12;
end

function [err,tol] = check_computable_bound()
[q,valid,reason]=computable_defect_bound(0.1,100,1e-6);
expected=(0.1+1e-4)/0.9;
err=max([abs(q-expected),double(~valid),double(strlength(reason)>0)]); tol=5e-15;
end

function [err,tol] = check_alpha_interval()
Nt=64; eta=1e-6; target=0.5;
out=alpha_bound_interval(Nt,eta,target);
if ~out.feasible, err=Inf; tol=0; return; end
mid=sqrt(out.lower*out.upper);
chi=mid*(Nt+2)^(3/2); kappa=mid^(-(Nt-1)/Nt);
[q,valid]=computable_defect_bound(chi,kappa,eta);
err=max(double(~valid),max(0,q-target)); tol=5e-10;
end

function [err,tol] = check_fgmres_bound_history(cfg)
c=build_cases('pilot',cfg); c=c(strcmp({c.outer_solver},'fgmres') & ...
    strcmp({c.problem_kind},'E1_regular_constant')); c=c(1); c.step_solver='dst';
p=make_problem(c,cfg); rhs=build_rhs(p); opts=solver_options(c,cfg,tic);
[state,~]=prepare_step_solver(p,'dst',opts.preconditioner);
r=right_fgmres(p,rhs.b,state,opts);
valid=~isempty(r.history) && all(r.history.defect_bound_holds) && ...
    all(r.history.mu_column<=r.history.defect_bound_qhat.*(1+1e-10)) && ...
    all(r.history.defect_bound_status=="verified");
err=double(~valid); tol=0;
end

function [err,tol] = check_richardson_bounds(cfg)
c=build_cases('pilot',cfg); c=c(strcmp({c.outer_solver},'richardson')); c=c(1);
c.step_solver='dst'; p=make_problem(c,cfg); rhs=build_rhs(p);
opts=solver_options(c,cfg,tic); [state,~]=prepare_step_solver(p,'dst',opts.preconditioner);
r=tt_richardson(p,rhs.b,state,opts); h=r.history;
valid=~isempty(h) && all(h.theta<=h.qhat_bound.*(1+1e-10)) && ...
    all(h.theta_product<=h.qhat_product.*(1+1e-10)) && ...
    all(h.defect_bound_status=="verified");
err=double(~valid); tol=0;
end

function [err,tol] = check_zero_right_hand_side(cfg)
c=build_cases('pilot',cfg); c=c(1); c.step_solver='dst';
p=make_problem(c,cfg); opts=solver_options(c,cfg,tic);
[state,~]=prepare_step_solver(p,'dst',opts.preconditioner);
r=right_fgmres(p,zeros(p.N_all_at_once,1),state,opts);
err=double(~strcmp(r.status,'initial_residual_zero') || r.relative_residual~=0); tol=0;
end

function [err,tol] = check_memory_metric_schema()
meta=struct('solve_time',1,'transform_time',2,'step_solve_time',3, ...
    'transform_additional_peak_bytes',11, ...
    'step_b_shared_full_bytes',12, ...
    'step_b_block_workspace_peak_bytes',13, ...
    'step_b_additional_peak_bytes',25, ...
    'tt_block_core_peak_bytes',5,'tt_block_core_volume_bytes',17);
m=preconditioner_metrics(meta);
valid=m.transform_additional_peak_bytes==11 && ...
    m.step_b_shared_full_bytes==12 && ...
    m.step_b_block_workspace_peak_bytes==13 && ...
    m.step_b_additional_peak_bytes==25 && ...
    m.tt_block_core_peak_bytes==5 && m.tt_block_core_volume_bytes==17;
err=double(~valid); tol=0;
end

function [err,tol] = check_partial_cache_transient_memory(cfg)
p=make_problem_example1(5,4,1e-3,cfg); c=build_cases('pilot',cfg); c=c(1);
opts=solver_options(c,cfg,tic);
opts.preconditioner.classical.available_memory_override_bytes=2*1024^3;
[state,~]=prepare_step_solver(p,'sparse_direct',opts.preconditioner);
g=randn(p.Ns,1)+1i*randn(p.Ns,1);
[~,first,state]=solve_step_block(g,1,p,state,opts.preconditioner,norm(g));
state.admissible_cache_bytes=state.actual_persistent_factor_bytes;
state.factor_policy='partial_lazy_cache';
[~,second,state]=solve_step_block(g,2,p,state,opts.preconditioner,norm(g));
s=randn(p.Ns*p.Nt,1)+1i*randn(p.Ns*p.Nt,1);
[~,meta]=apply_preconditioner(s,p,state,opts.preconditioner);
valid=first.success && second.success && ...
    strcmp(first.factor_policy,'cached_new') && ...
    strcmp(second.factor_policy,'streamed') && ...
    meta.solver_transient_peak_bytes==meta.step_b_additional_peak_bytes && ...
    meta.preconditioner_peak_storage_bytes>=meta.solver_transient_peak_bytes;
err=double(~valid); tol=0;
end

function [err,tol] = check_registry(~)
paperCfg = paper_settings('paper'); cases = build_cases('paper',paperCfg);
etaCases = cases(strcmp({cases.analysis_group},'eta_scan'));
baseline = cases(strcmp({cases.problem_kind},'E1_regular_constant') & ...
    strcmp({cases.outer_solver},'fgmres') & [cases.N]==63 & [cases.Nt]==64 & ...
    [cases.eta_target]==paperCfg.eta_base & strcmp({cases.alpha_label},'a0p01'));
values = sort(unique([[etaCases.eta_target],paperCfg.eta_base]));
valid = numel(cases)==24 && isscalar(baseline) && paperCfg.outer_tol==1e-6 && ...
    paperCfg.eta_base==1e-5 && paperCfg.outer_maxit_richardson==100 && ...
    isequal(paperCfg.tt.amen_target_ratios,[5,1,0.2]) && ...
    isequal(values,sort([1e-2,1e-3,1e-4,1e-5,1e-6,1e-7]));
comparison=build_comparison_cases('paper',paperCfg);
[figureCases]=build_figure_6_1_cases(paperCfg);
[~,e2]=max(strcmp({comparison.problem_kind},'E2_lprism_impulse'));
[~,e3]=max(strcmp({comparison.problem_kind},'E3_variable_medium'));
[direct,directCounts]=build_paper_comparison_cases(paperCfg);
[medium,mediumCounts]=build_medium_cases(paperCfg);
[e1,e1Counts]=build_example_cases('e1',paperCfg);
[e2Only,e2Counts]=build_example_cases('e2',paperCfg);
[e3Only,e3Counts]=build_example_cases('e3',paperCfg);
overlap=intersect(string({cases.shared_run_key}),string({comparison.shared_run_key}));
valid=valid && numel(comparison)==31 && numel(overlap)==12 && ...
    numel(direct)==23 && sum(directCounts)==67 && ...
    numel(medium)==6 && sum(mediumCounts)==18 && ...
    numel(e1)==8 && sum(e1Counts)==24 && ...
    numel(e2Only)==8 && sum(e2Counts)==24 && ...
    numel(e3Only)==6 && sum(e3Counts)==18 && ...
    all(strcmp({e3Only.medium_case},'Q4')) && ...
    numel(figureCases)==2 && ...
    all(strcmp({figureCases.alpha_label},'ath')) && ...
    numel(unique([figureCases.alpha]))==1 && ...
    nnz(strcmp({figureCases.outer_solver},'richardson'))==1 && ...
    nnz(strcmp({figureCases.outer_solver},'fgmres'))==1 && ...
    isequal(unique([medium.medium_separation_terms]),[2,4,8]) && ...
    isequal(unique(string({medium.medium_case})),["Q2","Q4","Q8"]) && ...
    nnz(strcmp({medium.step_solver},'ttamen'))==3 && ...
    nnz(strcmp({medium.step_solver},'sparse_iterative'))==3 && ...
    nnz(strcmp({direct.outer_solver},'richardson'))==1 && ...
    nnz(strcmp({direct.step_solver},'dst'))==4 && ...
    nnz(strcmp({direct.step_solver},'sparse_direct'))==4 && ...
    nnz(strcmp({direct.step_solver},'sparse_iterative'))==3 && ...
    nnz(strcmp({comparison.step_solver},'sparse_iterative'))==3 && ...
    paperCfg.comparison.repetitions==3 && ...
    paperCfg.comparison.long_case_repetitions==3 && ...
    paperCfg.comparison.warmup_repetitions==1 && ...
    strcmp(paperCfg.comparison.warmup_strategy, ...
        'once_per_backend_smallest_registered_grid') && ...
    isequal(paperCfg.paper.example1_grids,[15,16;31,32;63,64;71,72]) && ...
    isequal(paperCfg.direct.methods.E1_regular_constant,{'ttamen','dst'}) && ...
    isequal(paperCfg.direct.methods.E2_lprism_impulse,{'ttamen','sparse_direct'}) && ...
    isequal(paperCfg.direct.methods.E3_variable_medium,{'ttamen','sparse_iterative'}) && ...
    isequal(paperCfg.direct.grids.E3_variable_medium,[16,16;32,32;48,48]) && ...
    ~any(paperCfg.paper.example1_grids(:,1)==127) && ...
    paperCfg.performance_alpha.E1_regular_constant==1e-2 && ...
    paperCfg.performance_alpha.E2_lprism_impulse==3e-3 && ...
    paperCfg.performance_alpha.E3_variable_medium==3e-3 && ...
    comparison(e2).alpha==3e-3 && strcmp(comparison(e2).alpha_label,'a0p003') && ...
    comparison(e3).alpha==3e-3 && strcmp(comparison(e3).alpha_label,'a0p003') && ...
    paperCfg.alpha_delta==0.3 && ...
    paperCfg.iterative.single_factor_memory_fraction== ...
        paperCfg.classical.single_factor_memory_fraction && ...
    paperCfg.iterative.factor_cache_memory_fraction== ...
        paperCfg.classical.factor_cache_memory_fraction && ...
    ~contains(path,[filesep 'experimental' filesep 'qtt']);
err = double(~valid); tol = 0;
end

function [err,tol] = check_parameter_study_protocol()
study=parameter_study_settings();
valid=study.theory_delta==0.3 && ...
    isequal(study.alpha_candidates,[1e-3,1e-2,1e-1]) && ...
    isequal(study.alpha_grid,[31,32]) && ...
    study.approved_alpha==1e-2 && ...
    study.approved_delta==0.1;
err=double(~valid); tol=0;
end

function opts = small_options(p,cfg)
c = build_cases('pilot',cfg); c=c(1); c.N=p.N; c.Nt=p.Nt;
opts = solver_options(c,cfg,tic);
end

function [err,tol]=check_basic_wave_rhs(cfg)
c=struct('problem_kind','M0_basic_wave','N',5,'Nt',6,'alpha',3e-3);
p=make_problem(c,cfg); d=build_rhs(p);
[X,Y,Z]=ndgrid(p.x,p.x,p.x); expected=(1+X).*X.*(1-X).*Y.*(1-Y).*Z.*(1-Z);
B=reshape(d.b,p.Ns,p.Nt); first=expected(:)/p.tau^2;
second=-p.L*expected(:)/p.tau^2;
valid=p.T==1 && ~d.has_exact_solution && all(d.v0==0) && ...
 all(d.forcing(:)==0) && nnz(B(:,3:end))==0;
err=max([double(~valid),norm(d.u0-expected(:)),norm(B(:,1)-first),norm(B(:,2)-second)]);
tol=1e-13;
end

function [err,tol]=check_backslash_preconditioner(cfg)
p=make_problem_motivation(3,4,3e-3,cfg); c=struct('outer_solver','fgmres','eta_target',1e-5);
opts=solver_options(c,cfg,tic); [state,~]=prepare_step_solver(p,'sparse_backslash',opts.preconditioner);
v=randn(p.Ns*p.Nt,1)+1i*randn(p.Ns*p.Nt,1);
[z,meta,state]=apply_preconditioner(v,p,state,opts.preconditioner);
S=spdiags(ones(p.Nt,1),-1,p.Nt,p.Nt); S(1,p.Nt)=p.alpha;
P=(kron(speye(p.Nt)+S^2,p.L)-2*kron(S,speye(p.Ns)))/p.tau^2;
valid=meta.success && state.cached_factor_count==0 && state.persistent_storage_bytes==0 && ...
 strcmp(state.factor_policy,'backslash_each_call') && all([meta.blocks.accepted]);
[z0,m0]=apply_preconditioner(zeros(size(v)),p,state,opts.preconditioner);
valid=valid && m0.success && all(z0==0);
err=max(double(~valid),norm(P*z-v)/norm(v)); tol=1e-11;
end

function [err,tol]=check_spatial_tt_spectra(cfg)
p=make_problem_motivation(5,2,3e-3,cfg);
a=complex(zeros(5,5,5)); a(1,1,1)=1; a(2,2,2)=.1; a(3,3,3)=.01i;
W=[a(:),zeros(numel(a),1)]; d=analyze_block_compressibility(p,W,1e-5);
target=[1;.1;.01;0;0]; t=d.spectra(d.spectra.block==1,:);
valid=all(d.ranks{1,{'rank_1','rank_2'}}==3) && ...
 d.summary.max_relative_error<=1e-5 && d.summary.dense_bytes==16*numel(W) && ...
 abs(d.summary.storage_percent-100*sum(d.records.tt_entries)/numel(W))<1e-12;
err=max([double(~valid),norm(t.unfolding_1_normalized-target),norm(t.unfolding_2_normalized-target)]);
tol=1e-12;
end

function [err,tol]=check_optional_block_capture(cfg)
p=make_problem_motivation(5,6,3e-3,cfg); rhs=build_rhs(p);
c=struct('outer_solver','fgmres','eta_target',1e-5); opts=solver_options(c,cfg,tic);
opts.show_progress=false;
[state,~]=prepare_step_solver(p,'sparse_backslash',opts.preconditioner);
plain=right_fgmres(p,rhs.b,state,opts);
opts.preconditioner.capture_block_solutions=true;
[state,~]=prepare_step_solver(p,'sparse_backslash',opts.preconditioner);
captured=right_fgmres(p,rhs.b,state,opts);
valid=~isfield(plain,'block_solutions') && captured.iterations==plain.iterations && ...
 numel(captured.block_solutions)==captured.iterations;
err=norm(captured.solution-plain.solution)/norm(plain.solution);
for j=1:captured.iterations
 W=captured.block_solutions{j}; G=captured.block_right_hand_sides{j};
 valid=valid && isequal(size(W),[p.Ns,p.Nt]);
 for n=1:p.Nt
  res=norm(G(:,n)-p.time.a(n)*W(:,n)-p.time.b(n)*p.H*W(:,n))/norm(G(:,n));
  err=max(err,res);
 end
 d=analyze_block_compressibility(p,W,1e-5,j);
 valid=valid && d.summary.outer_iteration==j && ...
  all(d.records.outer_iteration==j) && all(d.spectra.outer_iteration==j) && ...
  all(d.ranks.outer_iteration==j) && height(d.ranks)==p.Nt;
end
err=max(err,double(~valid)); tol=1e-11;
end
