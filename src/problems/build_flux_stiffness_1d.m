function K = build_flux_stiffness_1d(valuesWithBoundary,h)
%BUILD_FLUX_STIFFNESS_1D Builds the symmetric flux-difference matrix for -d/dx(c du/dx).
% Input contains coefficient-factor values at x=0, the N interior nodes, and x=1. Interface coefficients
% use adjacent-node arithmetic means, so this construction is linear in c and supports termwise MPO assembly.

v = valuesWithBoundary(:);
N = numel(v)-2;
if N < 1, error('TTAMEN:FluxSize','The coefficient vector must contain at least one interior node.'); end
face = 0.5*(v(1:end-1)+v(2:end));
main = (face(1:N)+face(2:N+1))/h^2;
off = -face(2:N)/h^2;
K = spdiags([[off;0],main,[0;off]],-1:1,N,N);
end
