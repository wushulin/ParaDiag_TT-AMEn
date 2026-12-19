function operator = tt_kron_factors(factors)
%TT_KRON_FACTORS Builds an exact rank-one MPO term from matrix factors along the physical dimensions.

if isempty(factors)
    error('TTAMEN:EmptyFactors', 'At least one matrix factor is required.');
end
operator = tt_matrix(full(factors{1}));
for k = 2:numel(factors)
    operator = tkron(operator, tt_matrix(full(factors{k})));
end
end
