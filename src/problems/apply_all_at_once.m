function y = apply_all_at_once(u, problem)
%APPLY_ALL_AT_ONCE Applies the raw all-at-once operator K without forming the full matrix.

Ns = problem.Ns;
Nt = problem.Nt;
if numel(u) ~= Ns * Nt
    error('TTAMEN:VectorSize', 'All-at-once vector has the wrong length.');
end
U = reshape(u, Ns, Nt);
E = diag(ones(Nt-1, 1), -1);
B1 = eye(Nt) + E^2;
B2 = E;
Y = (problem.L * U * B1.' - 2 * U * B2.') / problem.tau^2;
y = Y(:);
end
