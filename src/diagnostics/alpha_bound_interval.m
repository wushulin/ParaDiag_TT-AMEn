function out = alpha_bound_interval(Nt,etaBlk,muTarget)
%ALPHA_BOUND_INTERVAL Computes the alpha interval meeting a target column-defect bound.
% For 0 < alpha < (Nt+2)^(-3/2), solve
%   etaBlk*alpha^(-(Nt-1)/Nt)
%   +(Nt+2)^(3/2)*(1+muTarget)*alpha-muTarget <= 0.

out = struct('feasible',false,'lower',NaN,'upper',NaN, ...
    'minimizer',NaN,'minimum_value',NaN,'reason',"");
if ~(isscalar(Nt) && isfinite(Nt) && Nt >= 2 && Nt == floor(Nt))
    out.reason = "invalid_Nt"; return;
end
if ~(isscalar(etaBlk) && isfinite(etaBlk) && etaBlk >= 0)
    out.reason = "invalid_block_residual"; return;
end
if ~(isscalar(muTarget) && isfinite(muTarget) && muTarget > 0 && muTarget < 1)
    out.reason = "invalid_mu_target"; return;
end

scale = (Nt+2)^(3/2);
power = (Nt-1)/Nt;
alphaMax = 1/scale;
if etaBlk == 0
    out.feasible = true;
    out.lower = 0;
    out.upper = muTarget/(scale*(1+muTarget));
    out.minimizer = 0;
    out.minimum_value = -muTarget;
    out.reason = "ok";
    return;
end

f = @(alpha) etaBlk*alpha.^(-power)+scale*(1+muTarget)*alpha-muTarget;
alpha0 = (power*etaBlk/(scale*(1+muTarget)))^(1/(power+1));
alpha0 = min(max(alpha0,realmin),alphaMax*(1-100*eps));
f0 = f(alpha0);
out.minimizer = alpha0;
out.minimum_value = f0;
if ~(isfinite(f0) && f0 <= 0)
    out.reason = "no_feasible_alpha";
    return;
end

out.lower = fzero(f,[realmin,alpha0]);
right = alphaMax*(1-100*eps);
if f(right) <= 0
    out.upper = right;
else
    out.upper = fzero(f,[alpha0,right]);
end
out.feasible = true;
out.reason = "ok";
end
