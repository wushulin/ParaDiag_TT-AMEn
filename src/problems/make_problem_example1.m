function problem = make_problem_example1(N,Nt,alpha,~)
%MAKE_PROBLEM_EXAMPLE1 Builds the constant-coefficient manufactured-solution problem on a regular cube.
% It is paper Example 1: Omega=(0,1)^3, T=2, H_h=-Delta_h, with exact solution
% a(x)a(y)a(z)log(1+t). The spatial operator is supplied as a sparse matrix and a three-term exact MPO.

h = 1/(N+1); x = (1:N)'*h;
e = ones(N,1); T1 = spdiags([-e,2*e,-e],-1:1,N,N)/h^2;
I1 = speye(N);
H = kron(speye(N^2),T1)+kron(I1,kron(T1,I1))+kron(T1,speye(N^2));

problem = base_problem('E1_regular_constant',N,Nt,2,alpha,x,h,H);
problem.tt_terms = {{T1,I1,I1},1;{I1,T1,I1},1;{I1,I1,T1},1};
problem.tt_projector_terms = {};
problem.data = struct('type','manufactured_log','has_exact_solution',true, ...
    'receiver_points',zeros(0,3),'snapshot_times',[]);
end

function p = base_problem(kind,N,Nt,T,alpha,x,h,H)
p = struct('kind',kind,'dimension',3,'N',N,'Ns',N^3, ...
    'N_tensor',N^3,'N_active',N^3,'N_system',N^3, ...
    'N_all_at_once',N^3*Nt,'Nt',Nt,'T',T, ...
    'tau',T/Nt,'alpha',alpha,'x',x,'h',h,'H',H,'H_background',H, ...
    'modes',[N,N,N],'background_modes',[N,N,N],'embedding',[], ...
    'restriction',[],'preconditioner',struct());
p.L = speye(p.Ns)+0.5*p.tau^2*p.H;
p.time = build_time_data(Nt,alpha,p.tau);
end
