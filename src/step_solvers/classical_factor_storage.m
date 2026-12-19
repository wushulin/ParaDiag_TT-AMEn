function [entries,bytes] = classical_factor_storage(factor)
%CLASSICAL_FACTOR_STORAGE Count stored entries and bytes in LU/ILU factors.
entries = 0;
bytes = 0;
names = {'L','U','P','Q'};
for k = 1:numel(names)
    name = names{k};
    if isfield(factor,name) && ~isempty(factor.(name))
        entries = entries + nnz(factor.(name));
        bytes = bytes + matlab_variable_bytes(factor.(name));
    end
end
end
