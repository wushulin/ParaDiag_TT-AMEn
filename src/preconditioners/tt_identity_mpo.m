function identity = tt_identity_mpo(modes)
%TT_IDENTITY_MPO Builds the exact rank-one MPO of identity matrices in each physical dimension.

factors = arrayfun(@(n) speye(n), modes, 'UniformOutput', false);
identity = tt_kron_factors(factors);
end
