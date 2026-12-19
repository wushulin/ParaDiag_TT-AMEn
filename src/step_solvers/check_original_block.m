function certificate = check_original_block(g,w,problem,n,options,rhsScale)
%CHECK_ORIGINAL_BLOCK Test a candidate using the original shifted-block residual.
% Accept when norm(g-A*w) <= options.block_tol*norm(g).
% For g=0, acceptance requires a zero residual.
a=problem.time.a(n); b=problem.time.b(n);
t0=tic;
rho=g-(a*w+b*(problem.H*w));
elapsed=toc(t0);
rhsNorm=norm(g);
residualNorm=norm(rho);
if rhsNorm > 0
    scale=rhsNorm;
    relativeResidual=residualNorm/rhsNorm;
else
    scale=0;
    if residualNorm == 0
        relativeResidual=0;
    else
        relativeResidual=Inf;
    end
end
threshold=options.block_tol*scale;
accepted=residualNorm<=threshold;
certificate=struct('success',accepted,'accepted',accepted,'reason','ok', ...
    'rhs_norm',rhsNorm,'acceptance_scale',scale, ...
    'acceptance_threshold',threshold,'res_original_block',residualNorm, ...
    'eta_original_block',relativeResidual, ...
    'relative_residual',relativeResidual, ...
    'true_residual_norm',residualNorm,'residual_check_time',elapsed, ...
    'residual_vector',rho);
if ~accepted, certificate.reason='inner_residual_failed'; end
% Record whether rhsScale matches norm(g).
certificate.supplied_rhs_scale=rhsScale;
certificate.rhs_scale_matches_norm=isequaln(rhsScale,rhsNorm) || ...
    (isfinite(rhsScale) && abs(rhsScale-rhsNorm) <= 10*eps(max(1,rhsNorm)));
end
