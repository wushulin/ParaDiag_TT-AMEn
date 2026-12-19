function value = deterministic_quantile(values,p)
%DETERMINISTIC_QUANTILE Linearly interpolated quantile without Statistics Toolbox.
values = sort(values(isfinite(values)));
if isempty(values)
    value = NaN;
    return;
end
if numel(values) == 1
    value = values;
    return;
end
position = 1 + (numel(values)-1)*p;
lo = floor(position);
hi = ceil(position);
value = values(lo) + (position-lo)*(values(hi)-values(lo));
end
