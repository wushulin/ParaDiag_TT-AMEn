function U = sequential_leapfrog_reference(problem,rhsData)
%SEQUENTIAL_LEAPFROG_REFERENCE Advances layer by layer with the same implicit leap-frog scheme.
% Compute the discrete reference for Example 2 and Example 3 receiver traces.

F = rhsData.forcing; u0 = rhsData.u0; v0 = rhsData.v0;
U = zeros(problem.Ns,problem.Nt);
U(:,1) = problem.L\(0.5*problem.tau^2*F(:,1)+problem.tau*v0+u0);
if problem.Nt == 1, return; end
U(:,2) = problem.L\(2*U(:,1)-problem.L*u0+problem.tau^2*F(:,2));
for n = 2:problem.Nt-1
    U(:,n+1) = problem.L\(2*U(:,n)-problem.L*U(:,n-1)+problem.tau^2*F(:,n+1));
end
end
