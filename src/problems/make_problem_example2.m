function problem = make_problem_example2(N,Nt,alpha,~)
%MAKE_PROBLEM_EXAMPLE2 Builds the local-impact problem on a three-dimensional L-shaped prism.
% The active region is ((0,1)^2\([1/2,1]^2))x(0,1). Raw residuals are always evaluated on the
% sparse active-node matrix; TT-AMEn uses a masked embedding MPO on the enclosing cube.

if mod(N,2) ~= 1
    error('TTAMEN:LPrismGridAlignment', ...
        'The L-shaped example requires odd N so that x=1/2 and y=1/2 are interior grid nodes.');
end

T = 1; h = 1/(N+1); x = (1:N)'*h;
e = ones(N,1); T1 = spdiags([-e,2*e,-e],-1:1,N,N)/h^2;
I1 = speye(N);
Hcube = kron(speye(N^2),T1)+kron(I1,kron(T1,I1))+kron(T1,speye(N^2));
% cut=(N+1)/2 is the grid node x=y=1/2. Boundary and notch-interior nodes are removed,
% so H=P*Hcube*E is the grid-aligned homogeneous-Dirichlet discretization.
cut = (N+1)/2;
active3 = true(N,N,N);
active3(cut:end,cut:end,:) = false;
active = active3(:);
index = find(active); na = numel(index); nbg = N^3;
P = sparse(1:na,index,1,na,nbg); E = P';
M = spdiags(double(active),0,nbg,nbg);
sigma = 12/h^2*sin(pi/(2*(N+1)))^2;
H = P*Hcube*E;
Hmanual = manual_active_laplacian(active,N,h);
discreteEquivalenceError = norm(Hmanual-H,'fro')/norm(H,'fro');

problem = struct('kind','E2_lprism_impulse','dimension',3,'N',N,'Ns',na, ...
    'N_tensor',nbg,'N_active',na,'N_system',na, ...
    'N_all_at_once',na*Nt,'Nt',Nt,'T',T,'tau',T/Nt,'alpha',alpha,'x',x,'h',h,'H',H, ...
    'H_background',Hcube,'H_embedded',M*Hcube*M+sigma*(speye(nbg)-M), ...
    'modes',[N,N,N],'background_modes',[N,N,N],'embedding',E, ...
    'restriction',P,'active_index',index,'active_indicator',active, ...
    'cut_index',cut,'cut_coordinate',x(cut),'grid_aligned_lshape',true, ...
    'lshape_discrete_equivalence_error',discreteEquivalenceError, ...
    'lshape_c',sigma,'lambda_lower_bound',sigma,'preconditioner',struct());
problem.L = speye(na)+0.5*problem.tau^2*H;
problem.time = build_time_data(Nt,alpha,problem.tau);
problem.tt_terms = {{T1,I1,I1},1;{I1,T1,I1},1;{I1,I1,T1},1};
q = double((1:N)' >= cut); Q = spdiags(q,0,N,N);
problem.tt_projector_terms = {{I1,I1,I1},1;{Q,Q,I1},-1};
problem.data = struct('type','lprism_ricker','has_exact_solution',false, ...
    'source_center',[0.25,0.25,0.50],'source_sigma',0.08, ...
    'ricker_f0',2,'ricker_t0',0.35, ...
    'receiver_points',[0.35,0.25,0.50;0.25,0.65,0.50;0.65,0.25,0.50], ...
    'snapshot_times',[0.35,0.60]);
end

function H=manual_active_laplacian(active,N,h)
index=find(active); map=zeros(N^3,1); map(index)=1:numel(index);
[ix,iy,iz]=ind2sub([N,N,N],index);
I=(1:numel(index))'; J=I; V=repmat(6/h^2,numel(index),1);
directions=[1,0,0;-1,0,0;0,1,0;0,-1,0;0,0,1;0,0,-1];
for d=1:6
    x=ix+directions(d,1); y=iy+directions(d,2); z=iz+directions(d,3);
    inside=x>=1 & x<=N & y>=1 & y<=N & z>=1 & z<=N;
    linear=zeros(size(x)); linear(inside)=sub2ind([N,N,N],x(inside),y(inside),z(inside));
    mapped=zeros(size(linear)); mapped(inside)=map(linear(inside));
    neighbor=inside & mapped>0;
    I=[I;find(neighbor)]; J=[J;mapped(neighbor)]; %#ok<AGROW>
    V=[V;repmat(-1/h^2,nnz(neighbor),1)]; %#ok<AGROW>
end
H=sparse(I,J,V,numel(index),numel(index));
end
