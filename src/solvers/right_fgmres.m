function result = right_fgmres(problem,b,state,options)
%RIGHT_FGMRES Unrestarted right-preconditioned FGMRES with the true original-system residual at each step.
% Store the full Arnoldi basis and preconditioned directions.
% Record block residuals, TT ranks, sweeps, and retry stages.

captureBlocks=isfield(options.preconditioner,'capture_block_solutions') && ...
    options.preconditioner.capture_block_solutions;
blockSolutions={}; blockRightHandSides={};
n = numel(b);
x0 = zeros(n,1,'like',b);
r0 = b-apply_all_at_once(x0,problem);
beta = norm(r0);
if beta == 0
    result = empty_result(x0,state);
    if captureBlocks
        result.block_solutions={}; result.block_right_hand_sides={};
    end
    return;
end

mmax = options.outer_maxit;
V = cell(mmax+1,1);
Z = cell(mmax,1);
H = zeros(mmax+1,mmax,'like',b);
V{1} = r0/beta;
records = repmat(record_template(),mmax,1);
blockRecords = cell(mmax,1);
status = 'maximum_iterations';
x = x0;
completed = 0;
gammaPrevious = 0;

for j = 1:mmax
    preOptions = options.preconditioner;
    if isfield(options,'adaptive_q_target') && isfinite(options.adaptive_q_target)
        muAllowed = options.adaptive_q_target*sqrt(max(0,1-gammaPrevious^2));
        budget = residual_budget_for_target(problem.Nt,problem.alpha,muAllowed);
        if ~budget.valid
            status = 'bound_infeasible';
            records(j).iteration = j;
            records(j).status = status;
            records(j).bound_failure_reason = budget.reason;
            completed = j;
            break;
        end
        % Set the block tolerance from the direction-residual budget.
        preOptions.block_tol = min(preOptions.block_tol,budget.eta_bound_limit);
        preOptions.tt.amen_tol = max(preOptions.tt.amen_tol_floor, ...
            preOptions.block_tol*preOptions.tt.amen_target_ratios);
    end
    [zj,pmeta,state] = apply_preconditioner(V{j},problem,state,preOptions);
    records(j).iteration = j;
    records(j) = attach_metrics(records(j),preconditioner_metrics(pmeta));
    blockRecords{j} = add_outer_iteration(pmeta.blocks,j);
    if ~pmeta.success
        status = ['invalid_inner:' pmeta.reason];
        records(j).status = status;
        completed = j;
        break;
    end

    if captureBlocks
        blockSolutions{j}=pmeta.block_solutions; %#ok<AGROW>
        blockRightHandSides{j}=pmeta.block_right_hand_sides; %#ok<AGROW>
    end
    Z{j} = zj;
    tArnoldi = tic;
    qOriginal = apply_all_at_once(zj,problem);
    records(j).mu_column = norm(V{j}-qOriginal);
    records(j).mu = records(j).mu_column; % Same direction-residual norm as mu_column
    gammaDenominatorSquared=1-gammaPrevious^2;
    records(j).guettel_gamma_valid=isfinite(gammaDenominatorSquared) && ...
        gammaDenominatorSquared>0;
    if records(j).guettel_gamma_valid
        records(j).guettel_gamma=records(j).mu_column/sqrt(gammaDenominatorSquared);
    else
        records(j).guettel_gamma=NaN;
        records(j).guettel_failure_reason="invalid_guettel_gamma_denominator";
    end
    gammaPrevious = records(j).guettel_gamma;
    [records(j).defect_bound_qhat,boundValid,boundReason] = ...
        computable_defect_bound(problem.alpha*(problem.Nt+2)^(3/2), ...
        problem.time.kappaV,pmeta.eta_blk);
    records(j).defect_bound_holds = boundValid && ...
        records(j).mu_column <= records(j).defect_bound_qhat*(1+1e-10);
    if ~boundValid
        records(j).defect_bound_status = "condition_invalid";
        records(j).bound_failure_reason = string(boundReason);
    elseif ~records(j).defect_bound_holds
        records(j).defect_bound_status = "observed_violation";
        records(j).bound_failure_reason = "observed_mu_exceeds_bound";
    else
        records(j).defect_bound_status = "verified";
    end
    q = qOriginal;
    for pass = 1:2
        for i = 1:j
            hij = V{i}'*q;
            H(i,j) = H(i,j)+hij;
            q = q-V{i}*hij;
        end
    end
    H(j+1,j) = norm(q);
    if H(j+1,j) > 10*eps(class(beta))*norm(qOriginal)
        V{j+1} = q/H(j+1,j);
    end
    records(j).outer_arnoldi_time = toc(tArnoldi);

    tUpdate = tic;
    rhsSmall = zeros(j+1,1,'like',b); rhsSmall(1) = beta;
    y = H(1:j+1,1:j)\rhsSmall;
    x = x0;
    for i = 1:j, x = x+Z{i}*y(i); end
    trueResidual = b-apply_all_at_once(x,problem);
    records(j).outer_update_time = toc(tUpdate);
    relres = norm(trueResidual)/norm(b);
    records(j).relative_residual = relres;
    records(j).krylov_storage = n*(2*j+1)+(j+1)*j;
    records(j).status = 'running';
    completed = j;
    if isfield(options,'show_progress') && options.show_progress
        fprintf(['        FGMRES %d: relres %.3e, eta %.3e, ', ...
            'mu %.3e, rank %.0f\n'],j,relres,pmeta.eta_blk, ...
            records(j).mu_column,pmeta.accepted_max_rank);
    end
    arnoldiStopped = H(j+1,j) <= 10*eps(class(beta))*norm(qOriginal);
    if relres <= options.outer_tol
        if arnoldiStopped, status = 'happy_breakdown'; else, status = 'converged'; end
        records(j).status = status; break;
    end
    if arnoldiStopped
        status = 'arnoldi_breakdown'; records(j).status = status; break;
    end
end

if completed == 0
    records = repmat(record_template(),0,1);
elseif completed < mmax
    records = records(1:completed);
elseif strcmp(status,'maximum_iterations')
    records(end).status = status;
end
result = struct('solution',x,'status',status,'solver',state.solver, ...
    'iterations',completed, ...
    'relative_residual',norm(b-apply_all_at_once(x,problem))/norm(b), ...
    'history',struct2table(records),'block_history',stack_blocks(blockRecords,completed), ...
    'state',state);
if captureBlocks
    result.block_solutions=blockSolutions;
    result.block_right_hand_sides=blockRightHandSides;
end
end

function t = add_outer_iteration(blocks,j)
t = struct2table(blocks);
t.outer_iteration = repmat(j,height(t),1);
end

function t = stack_blocks(cells,completed)
if completed == 0, t = table(); return; end
cells = cells(1:completed); cells = cells(~cellfun(@isempty,cells));
if isempty(cells), t = table(); else, t = vertcat(cells{:}); end
end

function record = record_template()
record = preconditioner_metrics([]);
record.iteration = 0;
record.relative_residual = NaN;
record.mu_column = NaN;
record.mu = NaN;
record.guettel_gamma = NaN;
record.guettel_gamma_valid = false;
record.guettel_failure_reason = "";
record.defect_bound_qhat = NaN;
record.defect_bound_holds = false;
record.defect_bound_status = "not_evaluated";
record.bound_failure_reason = "";
record.krylov_storage = 0;
record.outer_arnoldi_time = NaN;
record.outer_update_time = NaN;
% Set Richardson-only history fields to NaN.
record.theta = NaN;
record.qhat_bound = NaN;
record.theta_product = NaN;
record.qhat_product = NaN;
record.status = 'not_run';
end

function record = attach_metrics(record,metrics)
names = fieldnames(metrics);
for k = 1:numel(names), record.(names{k}) = metrics.(names{k}); end
end

function result = empty_result(x,state)
result = struct('solution',x,'status','initial_residual_zero', ...
    'solver',state.solver,'iterations',0,'relative_residual',0, ...
    'history',struct2table(repmat(record_template(),0,1)),'block_history',table(), ...
    'state',state);
end
