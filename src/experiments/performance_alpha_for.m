function alpha=performance_alpha_for(problemKind,cfg)
%PERFORMANCE_ALPHA_FOR Return the registered practical alpha for one problem.
if ~isfield(cfg,'performance_alpha') || ...
        ~isstruct(cfg.performance_alpha) || ...
        ~isfield(cfg.performance_alpha,problemKind)
    error('CODE3:PerformanceAlpha', ...
        'No formal performance alpha is registered for %s.',problemKind);
end
alpha=cfg.performance_alpha.(problemKind);
if ~isscalar(alpha) || ~isfinite(alpha) || alpha<=0 || alpha>=1
    error('CODE3:PerformanceAlpha', ...
        'The formal performance alpha for %s must lie in (0,1).',problemKind);
end
end
