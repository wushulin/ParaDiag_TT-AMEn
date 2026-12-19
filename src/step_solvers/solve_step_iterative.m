function [w,meta,state] = solve_step_iterative(g,n,problem,state,options,rhsScale)
%SOLVE_STEP_ITERATIVE Solve one complex block by GMRES with ILUTP.
A=problem.time.a(n)*speye(problem.Ns)+problem.time.b(n)*problem.H;
cacheEvent='streamed';
factorSetupTime=0;
if ~isempty(state.factors{n})
    factor=state.factors{n}; cacheEvent='cached_hit';
else
    setup=struct('type',state.iterative.ilu_type, ...
        'droptol',state.iterative.ilu_droptol, ...
        'udiag',state.iterative.ilu_udiag);
    try
        tFactor=tic;
        [L,U]=ilu(A,setup);
        factorSetupTime=toc(tFactor);
    catch ME
        w=zeros(size(g),'like',g);
        meta=failure_meta(g,A,ME); return;
    end
    factor=struct('L',L,'U',U,'kind','ilu');
    [factorEntries,factorBytes]=classical_factor_storage(factor);
    state.actual_peak_factor_entries=max(state.actual_peak_factor_entries,factorEntries);
    state.actual_peak_factor_bytes=max(state.actual_peak_factor_bytes,factorBytes);
    remaining=state.admissible_cache_bytes-state.actual_persistent_factor_bytes;
    if ~strcmp(state.factor_policy,'streamed') && ...
            factorBytes<=state.admissible_single_factor_bytes && factorBytes<=remaining
        state.factors{n}=factor;
        state.factor_storage_entries(n)=factorEntries;
        state.factor_storage_bytes(n)=factorBytes;
        state.cached_factor_count=nnz(~cellfun(@isempty,state.factors));
        state.actual_persistent_factor_entries=sum(state.factor_storage_entries);
        state.actual_persistent_factor_bytes=sum(state.factor_storage_bytes);
        state.persistent_storage_entries=state.actual_persistent_factor_entries;
        state.persistent_storage_bytes=state.actual_persistent_factor_bytes;
        if state.cached_factor_count==problem.Nt, state.factor_policy='cached'; end
        cacheEvent='cached_new';
    end
end
tol=max(state.iterative.minimum_tolerance, ...
    state.iterative.relative_tolerance_factor*options.block_tol);
tKrylov=tic;
% Suppress the GMRES tolerance warning during the timed solve.
% Record the GMRES flag and residual history; check the original block residual.
warningId='MATLAB:gmres:tooSmallTolerance';
warningState=warning('query',warningId);
warning('off',warningId);
warningCleanup=onCleanup(@() warning(warningState.state,warningId));
[w,flag,relres,iter,resvec]=gmres(A,g,state.iterative.restart,tol, ...
    state.iterative.maxit,factor.L,factor.U);
clear warningCleanup
krylovTime=toc(tKrylov);
certificate=check_original_block(g,w,problem,n,options,rhsScale);
[factorEntries,factorBytes]=classical_factor_storage(factor);
operatorBytes=matlab_variable_bytes(A);
transientFactorBytes=0;
if strcmp(cacheEvent,'streamed'), transientFactorBytes=factorBytes; end
denseCertificateBytes=16*5*numel(g);
meta=certificate;
meta.factor_setup_time=factorSetupTime;
meta.krylov_time=krylovTime;
meta.candidate_solve_time=factorSetupTime+krylovTime;
meta.solve_time=meta.candidate_solve_time; % Total candidate-solve time
meta.internal_residual_norm=NaN;
meta.internal_relative_residual=NaN;
gmresMeta=gmres_iteration_metadata(iter,state.iterative.restart,resvec);
meta.gmres_solution_iteration=gmresMeta.solution_iteration;
meta.gmres_outer_iteration=gmresMeta.outer_iteration;
meta.gmres_inner_iteration=gmresMeta.inner_iteration;
meta.gmres_work_iterations=gmresMeta.work_iterations;
meta.backend_iterations=meta.gmres_work_iterations;
meta.gmres_relres=relres;
meta.gmres_resvec_length=gmresMeta.resvec_length;
meta.gmres_preconditioned_residual_norm=NaN;
if ~isempty(resvec), meta.gmres_preconditioned_residual_norm=resvec(end); end
meta.sweeps=NaN; meta.amen_sweeps=NaN; meta.retries=0;
meta.accepted_rank=NaN; meta.peak_trial_rank=NaN;
meta.rhs_storage=numel(g); meta.accepted_solution_storage=numel(w);
meta.peak_trial_storage=numel(w); meta.shifted_operator_storage=nnz(A);
meta.operator_storage_entries=nnz(A);
meta.factor_storage_entries=factorEntries;
meta.shifted_operator_storage_bytes=operatorBytes;
meta.factor_storage_bytes=factorBytes; meta.gmres_flag=flag;
meta.factor_policy=cacheEvent; meta.tt_live_storage_bytes=0;
meta.dense_certificate_bytes=denseCertificateBytes;
meta.block_workspace_peak_bytes=operatorBytes+transientFactorBytes+denseCertificateBytes;
if ~meta.success, meta.reason=sprintf('gmres_flag_%d_original_residual_failed',flag); end
end

function meta=failure_meta(g,A,ME)
meta=struct('success',false,'accepted',false, ...
    'reason',['ilu_exception:' ME.identifier],'solve_time',0, ...
    'candidate_solve_time',0,'factor_setup_time',0,'krylov_time',0, ...
    'residual_check_time',0,'res_original_block',Inf, ...
    'eta_original_block',Inf,'relative_residual',Inf, ...
    'true_residual_norm',Inf,'residual_vector',zeros(size(g),'like',g), ...
    'internal_residual_norm',Inf,'internal_relative_residual',Inf, ...
    'backend_iterations',0,'gmres_solution_iteration',NaN, ...
    'gmres_outer_iteration',NaN,'gmres_inner_iteration',NaN, ...
    'gmres_work_iterations',0,'gmres_relres',NaN, ...
    'gmres_resvec_length',0,'gmres_preconditioned_residual_norm',NaN, ...
    'sweeps',NaN,'amen_sweeps',NaN,'retries',0, ...
    'accepted_rank',NaN,'peak_trial_rank',NaN,'rhs_storage',numel(g), ...
    'accepted_solution_storage',0,'peak_trial_storage',0, ...
    'shifted_operator_storage',nnz(A),'operator_storage_entries',nnz(A), ...
    'factor_storage_entries',NaN,'shifted_operator_storage_bytes', ...
    matlab_variable_bytes(A),'factor_storage_bytes',NaN,'gmres_flag',NaN, ...
    'factor_policy','failed','tt_live_storage_bytes',0, ...
    'dense_certificate_bytes',0,'block_workspace_peak_bytes',matlab_variable_bytes(A));
end
