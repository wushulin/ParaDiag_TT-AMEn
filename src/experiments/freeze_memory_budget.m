function cfg=freeze_memory_budget(cfg,probe)
%FREEZE_MEMORY_BUDGET Capture one conservative memory budget per run suite.
% Use one fixed memory budget for case admission and LU/ILU factor caching.

available=NaN; maxArray=NaN; physicalAvailable=NaN;
if nargin>=2
    available=double(probe.available_bytes);
    maxArray=double(probe.max_array_bytes);
    if isfield(probe,'physical_available_bytes')
        physicalAvailable=double(probe.physical_available_bytes);
    end
else
    try
        [info,systemInfo]=memory;
        available=double(info.MemAvailableAllArrays);
        maxArray=double(info.MaxPossibleArrayBytes);
        physicalAvailable=double(systemInfo.PhysicalMemory.Available);
    catch
    end
end
if ~isfinite(available) || available<=0, available=8*1024^3; end
reserve=cfg.resource.memory_reserve_gb*1024^3;
% Subtract the OS reserve from available physical RAM.
% Use MATLAB array-memory limits directly.
usable=cfg.resource.available_memory_fraction*available;
if isfinite(physicalAvailable) && physicalAvailable>0
    usable=min(usable,max(0,physicalAvailable-reserve));
end
if isfinite(maxArray) && maxArray>0
    usable=min(usable,maxArray);
end
if ~isfinite(usable) || usable<=0
    error('CODE3:MemoryBudget','No positive common memory budget is available.');
end
cfg.resource.memory_snapshot_available_bytes=available;
cfg.resource.memory_snapshot_max_array_bytes=maxArray;
cfg.resource.memory_snapshot_physical_available_bytes=physicalAvailable;
cfg.resource.available_memory_override_bytes=usable;
cfg.classical.available_memory_override_bytes=usable;
cfg.iterative.available_memory_override_bytes=usable;
end
