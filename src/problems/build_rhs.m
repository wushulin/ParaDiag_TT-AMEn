function data = build_rhs(problem)
%BUILD_RHS Builds the PDE right-hand side for the implicit leap-frog scheme.
% Sample the forcing and initial data and assemble the leap-frog right-hand side.

tForce = (0:problem.Nt-1)*problem.tau;
x = problem.x; [X,Y,Z] = ndgrid(x,x,x);
u0bg = zeros(problem.N^3,1); v0bg = zeros(problem.N^3,1);

switch problem.data.type
    case 'basic_wave'
        initial=(1+X).*X.*(1-X).*Y.*(1-Y).*Z.*(1-Z);
        u0bg=initial(:);
        Fbg=zeros(problem.N^3,problem.Nt);
        exactBg=[];
    case 'manufactured_log'
        ax = X.*(X-1); ay = Y.*(Y-1); az = Z.*(Z-1);
        phi = ax.*ay.*az;
        v0bg = phi(:);
        Fbg = zeros(problem.N^3,problem.Nt);
        for j = 1:problem.Nt
            tj = tForce(j);
            fj = -phi/(1+tj)^2-2*log1p(tj)*(ay.*az+ax.*az+ax.*ay);
            Fbg(:,j) = fj(:);
        end
        tSolution = (1:problem.Nt)*problem.tau;
        exactBg = phi(:)*log1p(tSolution);
    case {'lprism_ricker','variable_ricker'}
        c = problem.data.source_center; sig = problem.data.source_sigma;
        source = exp(-((X-c(1)).^2+(Y-c(2)).^2+(Z-c(3)).^2)/(2*sig^2));
        dt = tForce-problem.data.ricker_t0;
        pulse = (1-2*pi^2*problem.data.ricker_f0^2*dt.^2).* ...
            exp(-pi^2*problem.data.ricker_f0^2*dt.^2);
        Fbg = source(:)*pulse;
        exactBg = [];
    otherwise
        error('TTAMEN:ProblemData','Unknown load type.');
end

if ~isempty(problem.restriction)
    F = problem.restriction*Fbg;
    u0 = problem.restriction*u0bg; v0 = problem.restriction*v0bg;
% Restrict the exact solution to active nodes when available.
    if isempty(exactBg)
        exact = zeros(problem.Ns,0);
    else
        exact = problem.restriction*exactBg;
    end
else
    F = Fbg; u0 = u0bg; v0 = v0bg; exact = exactBg;
end

B = F;
B(:,1) = 0.5*F(:,1)+v0/problem.tau+u0/problem.tau^2;
if problem.Nt >= 2
    B(:,2) = F(:,2)-problem.L*u0/problem.tau^2;
end
data = struct('b',B(:),'forcing',F,'u0',u0,'v0',v0, ...
    'exact_solution',exact(:),'has_exact_solution',~isempty(exact));
end
