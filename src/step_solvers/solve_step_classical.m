function [w,meta,state] = solve_step_classical(g,n,problem,state,options,rhsScale)
%SOLVE_STEP_CLASSICAL Apply sparse LU with persistent budget-limited caching.
A=problem.time.a(n)*speye(problem.Ns)+problem.time.b(n)*problem.H;
cacheEvent='streamed';
factor=[];
factorSetupTime=0;
if ~isempty(state.factors{n})
    factor=state.factors{n};
    cacheEvent='cached_hit';
else
    tFactor=tic;
    factor=make_factor(A);
    factorSetupTime=toc(tFactor);
    [factorEntries,factorBytes]=classical_factor_storage(factor);
    state.actual_peak_factor_entries=max(state.actual_peak_factor_entries,factorEntries);
    state.actual_peak_factor_bytes=max(state.actual_peak_factor_bytes,factorBytes);
    remaining=state.admissible_cache_bytes-state.actual_persistent_factor_bytes;
    canCache=~strcmp(state.factor_policy,'streamed') && ...
        factorBytes<=state.admissible_single_factor_bytes && factorBytes<=remaining;
    if canCache
        state.factors{n}=factor;
        state.factor_storage_entries(n)=factorEntries;
        state.factor_storage_bytes(n)=factorBytes;
        state.cached_factor_count=nnz(~cellfun(@isempty,state.factors));
        state.actual_persistent_factor_entries=sum(state.factor_storage_entries);
        state.actual_persistent_factor_bytes=sum(state.factor_storage_bytes);
        state.persistent_storage_entries=state.actual_persistent_factor_entries;
        state.persistent_storage_bytes=state.actual_persistent_factor_bytes;
        if state.cached_factor_count==problem.Nt
            state.factor_policy='cached';
        else
            state.factor_policy='partial_lazy_cache';
        end
        cacheEvent='cached_new';
    end
end
tTriangular=tic;
w=factor.Q*(factor.U\(factor.L\(factor.P*g)));
triangularSolveTime=toc(tTriangular);
[factorEntries,factorBytes]=classical_factor_storage(factor);
certificate=check_original_block(g,w,problem,n,options,rhsScale);
operatorBytes=matlab_variable_bytes(A);
transientFactorBytes=0;
if strcmp(cacheEvent,'streamed'), transientFactorBytes=factorBytes; end
denseCertificateBytes=16*4*numel(g);
blockWorkspaceBytes=operatorBytes+transientFactorBytes+denseCertificateBytes;
meta=certificate;
meta.factor_setup_time=factorSetupTime;
meta.triangular_solve_time=triangularSolveTime;
meta.krylov_time=0;
meta.candidate_solve_time=factorSetupTime+triangularSolveTime;
meta.solve_time=meta.candidate_solve_time;
meta.internal_residual_norm=NaN;
meta.internal_relative_residual=NaN;
meta.backend_iterations=1;
meta.sweeps=NaN; meta.amen_sweeps=NaN; meta.retries=0;
meta.accepted_rank=NaN; meta.peak_trial_rank=NaN;
meta.rhs_storage=numel(g); meta.accepted_solution_storage=numel(w);
meta.peak_trial_storage=numel(w); meta.shifted_operator_storage=nnz(A);
meta.operator_storage_entries=nnz(A);
meta.factor_storage_entries=factorEntries;
meta.shifted_operator_storage_bytes=operatorBytes;
meta.factor_storage_bytes=factorBytes; meta.gmres_flag=NaN;
meta.gmres_solution_iteration=NaN; meta.gmres_outer_iteration=NaN;
meta.gmres_inner_iteration=NaN; meta.gmres_work_iterations=NaN;
meta.gmres_relres=NaN; meta.gmres_resvec_length=NaN;
meta.gmres_preconditioned_residual_norm=NaN;
meta.factor_policy=cacheEvent; meta.tt_live_storage_bytes=0;
meta.dense_certificate_bytes=denseCertificateBytes;
meta.block_workspace_peak_bytes=blockWorkspaceBytes;
end

function factor=make_factor(A)
[L,U,P,Q]=lu(A);
factor=struct('L',L,'U',U,'P',P,'Q',Q,'kind','lu');
end
