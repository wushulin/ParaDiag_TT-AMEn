function values = block_residual_budget(Nt,alpha,cfg)
%BLOCK_RESIDUAL_BUDGET Computes an admissible raw block-residual limit from a column-defect target.
% The returned residual limit is sufficient for mu <= cfg.mu_target.

values = residual_budget_for_target(Nt,alpha,cfg.mu_target);
end
