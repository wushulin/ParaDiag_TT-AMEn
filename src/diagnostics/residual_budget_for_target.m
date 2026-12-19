function out = residual_budget_for_target(Nt,alpha,target)
%RESIDUAL_BUDGET_FOR_TARGET Computes a sufficient raw block-residual limit for a target column defect.
chi = alpha*(Nt+2)^(3/2);
kappa = alpha^(-(Nt-1)/Nt);
etaLimit = (target-(1+target)*chi)/kappa;
valid = isfinite(etaLimit) && chi >= 0 && chi < 1 && ...
    isfinite(kappa) && kappa > 0 && target > 0 && etaLimit > 0;
reason = "ok";
if ~valid
    etaLimit = NaN;
    reason = "bound_infeasible";
end
out = struct('chi_upper',chi,'kappa_V',kappa, ...
    'eta_bound_limit',etaLimit,'valid',valid,'reason',reason);
end
