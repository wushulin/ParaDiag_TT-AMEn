function report = check_resources(c,cfg)
%CHECK_RESOURCES Estimate FGMRES and block-workspace memory for case admission.
% Outer-vector storage uses cfg.resource.planning_outer_iterations.

backgroundDof = c.N^3;
if strcmp(c.problem_kind,'E2_lprism_impulse')
    activeDof = backgroundDof-c.N*((c.N+1)/2)^2;
else
    activeDof = backgroundDof;
end
unknowns = activeDof*c.Nt;
if strcmp(c.outer_solver,'fgmres')
    planned = min(cfg.outer_maxit_fgmres,cfg.resource.planning_outer_iterations);
    vectorFactor = 2*planned+5;
else
    vectorFactor = 8;
end
outerBytes = unknowns*vectorFactor*cfg.resource.complex_bytes;
transformBytes = 4*unknowns*cfg.resource.complex_bytes;
spatialNnz = 7*backgroundDof;
sparseBytes = spatialNnz*(cfg.resource.real_bytes+2*cfg.resource.index_bytes);
estimate = 1.25*(outerBytes+transformBytes+sparseBytes);

available = NaN; total = NaN;
if isfield(cfg.resource,'available_memory_override_bytes') && ...
        isfinite(cfg.resource.available_memory_override_bytes)
    limit=double(cfg.resource.available_memory_override_bytes);
    available=field_or(cfg.resource,'memory_snapshot_available_bytes',NaN);
    total=field_or(cfg.resource,'memory_snapshot_max_array_bytes',NaN);
else
    try
        info = memory;
        available = info.MemAvailableAllArrays;
        total = info.MaxPossibleArrayBytes;
    catch
    end
    if isfinite(available)
        limit = cfg.resource.available_memory_fraction*available;
        if isfinite(total)
            limit = min(limit,max(0,total-cfg.resource.memory_reserve_gb*1024^3));
        end
    else
        limit = NaN;
    end
end
if isfinite(limit), passed=estimate<=limit; else, passed=true; end
if passed, reason = 'ok'; else, reason = 'estimated_memory_limit'; end
report = struct('active_spatial_dof',activeDof,'background_spatial_dof',backgroundDof, ...
    'all_at_once_unknowns',unknowns,'estimated_peak_bytes',estimate, ...
    'estimated_outer_bytes',outerBytes,'estimated_transform_bytes',transformBytes, ...
    'available_bytes',available,'max_array_bytes',total, ...
    'admissible_bytes',limit,'passed',passed,'reason',reason);
end

function value=field_or(s,name,fallback)
if isfield(s,name), value=s.(name); else, value=fallback; end
end
