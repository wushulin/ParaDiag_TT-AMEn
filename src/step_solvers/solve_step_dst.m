function [w,meta] = solve_step_dst(g,n,problem,state,options,rhsScale)
%SOLVE_STEP_DST Solves a complex-shifted block on the regular domain with three-dimensional orthogonal DST-I.
tSolve=tic;
G=reshape(g,problem.N,problem.N,problem.N);
denominator=problem.time.a(n)+problem.time.b(n)*state.lambda3;
W=dst3(G)./denominator;
w=reshape(dst3(W),[],1);
solveTime=toc(tSolve);
certificate=check_original_block(g,w,problem,n,options,rhsScale);
meta=common_meta(certificate,solveTime,state,'spectral');
end

function Y=dst3(X)
Y=dst_dim(X,1); Y=dst_dim(Y,2); Y=dst_dim(Y,3);
end

function Y=dst_dim(X,dim)
order=[dim,setdiff(1:ndims(X),dim,'stable')];
Xp=permute(X,order); n=size(Xp,1); rest=numel(Xp)/n;
M=reshape(Xp,n,rest);
extension=[zeros(1,rest,'like',M);M;zeros(1,rest,'like',M);-flipud(M)];
F=fft(extension,[],1);
M=1i*sqrt(2/(n+1))/2*F(2:n+1,:);
Y=ipermute(reshape(M,size(Xp)),order);
end

function m=common_meta(certificate,solveTime,state,policy)
% The DST spectrum is persistent state.  The block workspace counts only
% transient complex arrays, including conservative FFT-extension storage.
blockWorkspaceBytes=16*8*numel(state.lambda3);
m=certificate;
m.solve_time=solveTime;
m.candidate_solve_time=solveTime;
m.factor_setup_time=0; m.krylov_time=0; m.triangular_solve_time=0;
m.internal_residual_norm=NaN;
m.internal_relative_residual=NaN;
m.backend_iterations=1;
m.sweeps=NaN; m.amen_sweeps=NaN; m.retries=0; m.accepted_rank=NaN;
m.peak_trial_rank=NaN; m.rhs_storage=numel(state.lambda3);
m.accepted_solution_storage=numel(state.lambda3);
m.peak_trial_storage=numel(state.lambda3);
m.shifted_operator_storage=numel(state.lambda3);
m.operator_storage_entries=numel(state.lambda3);
m.shifted_operator_storage_bytes=8*numel(state.lambda3);
m.factor_storage_entries=0; m.factor_storage_bytes=0;
m.gmres_flag=NaN; m.factor_policy=policy;
m.gmres_solution_iteration=NaN; m.gmres_outer_iteration=NaN;
m.gmres_inner_iteration=NaN; m.gmres_work_iterations=NaN;
m.gmres_relres=NaN; m.gmres_resvec_length=NaN;
m.gmres_preconditioned_residual_norm=NaN;
m.tt_live_storage_bytes=0;
m.dense_certificate_bytes=16*3*numel(state.lambda3);
m.block_workspace_peak_bytes=blockWorkspaceBytes;
end
