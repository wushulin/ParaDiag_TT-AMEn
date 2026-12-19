function [w,meta]=solve_step_backslash(g,n,p,options,rhsScale)
%SOLVE_STEP_BACKSLASH MATLAB sparse A\g, including factorization each call.
% Factor/workspace sizes internal to mldivide are not measured by this backend.
tAssemble=tic;
A=p.time.a(n)*speye(p.Ns)+p.time.b(n)*p.H;
assemblyTime=toc(tAssemble);
tSolve=tic;
w=A\g;
solveTime=toc(tSolve);
meta=check_original_block(g,w,p,n,options,rhsScale);
meta.solve_time=solveTime; meta.candidate_solve_time=solveTime;
meta.operator_assembly_time=assemblyTime;
meta.factor_setup_time=NaN; meta.triangular_solve_time=NaN; meta.krylov_time=0;
meta.backend_iterations=1; meta.sweeps=NaN; meta.amen_sweeps=NaN;
meta.retries=0; meta.accepted_rank=NaN; meta.peak_trial_rank=NaN;
meta.rhs_storage=numel(g); meta.accepted_solution_storage=numel(w);
meta.peak_trial_storage=numel(w); meta.shifted_operator_storage=nnz(A);
meta.operator_storage_entries=nnz(A); meta.factor_storage_entries=NaN;
meta.factor_storage_bytes=NaN; meta.gmres_flag=NaN;
meta.factor_policy='backslash_each_call';
end
