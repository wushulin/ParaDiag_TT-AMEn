function count = tt_storage_count(object)
%TT_STORAGE_COUNT Counts scalar entries stored in TT/MPO cores.

try
    count = numel(object.core);
catch
    try
        count = numel(object.tt.core);
    catch
        count = NaN;
    end
end
end
