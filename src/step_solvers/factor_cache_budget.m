function budget=factor_cache_budget(limits)
%FACTOR_CACHE_BUDGET Common LU/ILU memory limits from one availability value.
availableBytes=available_memory_bytes(limits);
budget=struct( ...
    'available_memory_bytes',availableBytes, ...
    'admissible_single_factor_bytes', ...
        limits.single_factor_memory_fraction*availableBytes, ...
    'admissible_cache_bytes', ...
        limits.factor_cache_memory_fraction*availableBytes);
end

function bytes=available_memory_bytes(limits)
if isfield(limits,'available_memory_override_bytes') && ...
        isfinite(limits.available_memory_override_bytes)
    bytes=double(limits.available_memory_override_bytes);
    return;
end
bytes=Inf;
try
    info=memory;
    bytes=double(info.MemAvailableAllArrays);
catch
end
if ~isfinite(bytes) || bytes<=0, bytes=8*1024^3; end
end
