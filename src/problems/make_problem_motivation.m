function p=make_problem_motivation(N,Nt,alpha,~)
% Set up the homogeneous wave problem for Example 2.1.
h=1/(N+1); x=(1:N)'*h; e=ones(N,1); I=speye(N);
K=spdiags([-e,2*e,-e],-1:1,N,N)/h^2;
H=kron(speye(N^2),K)+kron(I,kron(K,I))+kron(K,speye(N^2));
p=struct('kind','M0_basic_wave','dimension',3,'N',N,'Ns',N^3, ...
 'N_tensor',N^3,'N_active',N^3,'N_system',N^3,'N_all_at_once',N^3*Nt, ...
 'Nt',Nt,'T',1,'tau',1/Nt,'alpha',alpha,'x',x,'h',h,'H',H,'H_background',H, ...
 'modes',[N,N,N],'background_modes',[N,N,N],'embedding',[],'restriction',[], ...
 'preconditioner',struct());
p.L=speye(p.Ns)+0.5*p.tau^2*H;
p.time=build_time_data(Nt,alpha,p.tau);
p.data=struct('type','basic_wave','has_exact_solution',false, ...
 'receiver_points',zeros(0,3),'snapshot_times',[]);
p.tt_terms={{K,I,I},1;{I,K,I},1;{I,I,K},1};
p.tt_projector_terms={};
end
