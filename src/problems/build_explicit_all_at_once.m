function K = build_explicit_all_at_once(problem)
%BUILD_EXPLICIT_ALL_AT_ONCE Explicitly assembles the sparse all-at-once matrix for small algebraic tests.

Nt = problem.Nt;
E = spdiags(ones(Nt, 1), -1, Nt, Nt);
B1 = speye(Nt) + E^2;
K = (kron(B1, problem.L) - 2*kron(E, speye(problem.Ns))) / problem.tau^2;
end
