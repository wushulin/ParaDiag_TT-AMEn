function A = kron_sparse_factors(factors)
%KRON_SPARSE_FACTORS Assembles a Kronecker term in MATLAB ndgrid vectorization order.
% factors{1} is the fastest-varying x dimension; the final matrix is Ad kron ... kron A2 kron A1.

A = sparse(factors{end});
for k = numel(factors)-1:-1:1
    A = kron(A,sparse(factors{k}));
end
end
