function problem = make_problem_example3(N,Nt,alpha,caseSpec)
%MAKE_PROBLEM_EXAMPLE3 Construct the three-dimensional variable-medium case.
% Q4 contains a layer and two Gaussian inclusions.
% Normalize Q2 and Q8 to the Q4 coefficient range on a fixed reference grid.

mediumCase=field_or(caseSpec,'medium_case','Q4');
[terms,mediumMeta]=medium_terms(N,mediumCase);
T=1; h=1/(N+1); x=(1:N)'*h;

H=sparse(N^3,N^3);
ttTerms=cell(3*size(terms,1),2); row=0;
for q=1:size(terms,1)
    scale=terms{q,1}; fx=terms{q,2}; fy=terms{q,3}; fz=terms{q,4};
    D={spdiags(fx(2:end-1),0,N,N),spdiags(fy(2:end-1),0,N,N), ...
        spdiags(fz(2:end-1),0,N,N)};
    K={build_flux_stiffness_1d(fx,h),build_flux_stiffness_1d(fy,h), ...
        build_flux_stiffness_1d(fz,h)};
    for axis=1:3
        factors=D; factors{axis}=K{axis};
        H=H+scale*kron_sparse_factors(factors);
        row=row+1; ttTerms(row,:)={factors,scale};
    end
end
H=0.5*(H+H');

kappaAll=evaluate_terms(terms);
kappa=kappaAll(2:end-1,2:end-1,2:end-1);
if min(kappa(:))<=0.5
    error('TTAMEN:CoefficientPD', ...
        'The normalized heterogeneous coefficient must exceed 0.5.');
end

problem=struct('kind','E3_variable_medium','dimension',3,'N',N,'Ns',N^3, ...
    'N_tensor',N^3,'N_active',N^3,'N_system',N^3, ...
    'N_all_at_once',N^3*Nt,'Nt',Nt,'T',T,'tau',T/Nt,'alpha',alpha,'x',x,'h',h,'H',H, ...
    'H_background',H,'modes',[N,N,N],'background_modes',[N,N,N], ...
    'embedding',[],'restriction',[],'preconditioner',struct(), ...
    'coefficient_values',kappa,'coefficient_min',min(kappa(:)), ...
    'coefficient_max',max(kappa(:)), ...
    'coefficient_reference_min',mediumMeta.reference_min, ...
    'coefficient_reference_max',mediumMeta.reference_max, ...
    'coefficient_separation_terms',size(terms,1), ...
    'medium_case',mediumMeta.id,'medium_inclusion_count',mediumMeta.inclusion_count, ...
    'medium_normalization_scale',mediumMeta.scale, ...
    'medium_normalization_shift',mediumMeta.shift);
problem.L=speye(problem.Ns)+0.5*problem.tau^2*H;
problem.time=build_time_data(Nt,alpha,problem.tau);
problem.tt_terms=ttTerms;
problem.tt_projector_terms={};
problem.data=struct('type','variable_ricker','has_exact_solution',false, ...
    'source_center',[0.18,0.50,0.50],'source_sigma',0.07, ...
    'ricker_f0',2,'ricker_t0',0.35, ...
    'receiver_points',[0.35,0.50,0.50;0.58,0.50,0.50;0.82,0.50,0.50], ...
    'snapshot_times',[0.35,0.60]);
end

function [terms,meta]=medium_terms(N,mediumCase)
nodes=[0;(1:N)'/(N+1);1];
R=medium_rank(mediumCase);
raw=raw_medium_terms(nodes,R);
reference=linspace(0,1,65)';
baseline=raw_medium_terms(reference,4);
baseValues=evaluate_terms(baseline)-1;
targetMin=min(baseValues(:)); targetMax=max(baseValues(:));

if R==4
    scale=1; shift=0;
else
    rawReference=raw_medium_terms(reference,R);
    values=evaluate_terms(rawReference)-1;
    rawMin=min(values(:)); rawMax=max(values(:));
    scale=(targetMax-targetMin)/(rawMax-rawMin);
    shift=targetMin-scale*rawMin;
end
terms=raw;
terms{1,1}=1+shift;
for q=2:size(terms,1), terms{q,1}=scale*terms{q,1}; end
meta=struct('id',sprintf('Q%d',R),'inclusion_count',max(0,R-2), ...
    'scale',scale,'shift',shift,'reference_min',1+targetMin, ...
    'reference_max',1+targetMax);
end

function terms=raw_medium_terms(nodes,R)
one=ones(size(nodes));
centers=[.35,.45,.50;.70,.60,.45;.22,.25,.28;.78,.28,.72; ...
    .28,.76,.72;.74,.78,.24];
weights=[.35,.45,.30,.30,.25,.25];
if R==2
    inclusionCount=0;
elseif R==4
    inclusionCount=2;
elseif R==8
    inclusionCount=6;
else
    error('TTAMEN:MediumCase','Supported medium ranks are Q2, Q4, and Q8.');
end
terms=cell(R,4);
terms(1,:)={1,one,one,one};
terms(2,:)={.25,one,one,tanh(12*(nodes-.5))};
for q=1:inclusionCount
    c=centers(q,:);
    terms(q+2,:)={weights(q),exp(-35*(nodes-c(1)).^2), ...
        exp(-35*(nodes-c(2)).^2),exp(-35*(nodes-c(3)).^2)};
end
end

function value=evaluate_terms(terms)
n=numel(terms{1,2}); value=zeros(n,n,n);
for q=1:size(terms,1)
    [X,Y,Z]=ndgrid(terms{q,2},terms{q,3},terms{q,4});
    value=value+terms{q,1}*(X.*Y.*Z);
end
end

function R=medium_rank(value)
tag=upper(char(string(value)));
switch tag
    case {'Q2','LAYERED','LOW'}
        R=2;
    case {'Q4','BASELINE','TWO_INCLUSIONS','MEDIUM'}
        R=4;
    case {'Q8','SIX_INCLUSIONS','HIGH'}
        R=8;
    otherwise
        error('TTAMEN:MediumCase','Unknown medium case: %s.',tag);
end
end

function value=field_or(s,name,fallback)
if isstruct(s) && isfield(s,name), value=s.(name); else, value=fallback; end
end
