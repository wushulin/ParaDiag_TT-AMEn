function time = build_time_data(Nt, alpha, tau)
%BUILD_TIME_DATA Computes eigenvalues and weighted scaling for alpha-circulant time diagonalization.

k = (0:Nt-1)';
lambda2 = alpha^(1/Nt) * exp(2*pi*1i*k/Nt);
lambda1 = 1 + lambda2.^2;
time.Nt = Nt;
time.alpha = alpha;
time.tau = tau;
time.gamma = alpha.^((0:Nt-1)/Nt);
time.lambda2 = lambda2;
time.lambda1 = lambda1;
time.a = (1 - lambda2).^2;
time.b = 0.5 * tau^2 * lambda1;
time.kappaV = alpha^(-(Nt-1)/Nt);
end
