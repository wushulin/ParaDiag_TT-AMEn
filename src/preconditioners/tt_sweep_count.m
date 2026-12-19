function count = tt_sweep_count(testdata)
%TT_SWEEP_COUNT Count completed sweeps from AMEn local-residual records.

count = 0;
if ~iscell(testdata) || isempty(testdata)
    return;
end
if numel(testdata) >= 3 && ~isempty(testdata{3})
    % Count nonempty local-residual records at each sweep.
    used = any(isfinite(testdata{3}) & testdata{3} ~= 0, 1);
    count = nnz(used);
elseif ~isempty(testdata{1})
    count = nnz(any(testdata{1} ~= 0, 1));
end
end
