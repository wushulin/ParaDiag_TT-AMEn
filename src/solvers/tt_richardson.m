function result = tt_richardson(problem,b,state,options)
%TT_RICHARDSON Solve by preconditioned Richardson iteration.
% Record original-system residuals and the corresponding residual-product bounds.

u = zeros(size(b),'like',b);
r = b;
r0norm = norm(r);
records = repmat(record_template(),options.outer_maxit,1);
blockRecords = cell(options.outer_maxit,1);
thetaProduct = 1; qhatProduct = 1;
chiUpperBound = problem.alpha*(problem.Nt+2)^(3/2);
status = 'maximum_iterations';
completed = 0;

for k = 1:options.outer_maxit
    if norm(r) == 0
        status = 'exact_zero_residual'; break;
    end
    [z,meta,state] = apply_preconditioner(r,problem,state,options.preconditioner);
    records(k).iteration = k;
    records(k) = attach_metrics(records(k),preconditioner_metrics(meta));
    blockRecords{k} = add_outer_iteration(meta.blocks,k);
    if ~meta.success
        status = ['invalid_inner:' meta.reason];
        records(k).status = status; completed = k; break;
    end
    tUpdate=tic;
    rNew = r-apply_all_at_once(z,problem);
    theta = norm(rNew)/norm(r);
    [qhat,boundValid,boundReason] = computable_defect_bound(chiUpperBound, ...
        problem.time.kappaV,meta.eta_blk);
    thetaProduct = thetaProduct*theta;
    qhatProduct = qhatProduct*qhat;
    u = u+z; r = rNew;
    records(k).outer_update_time=toc(tUpdate);
    records(k).relative_residual = norm(r)/r0norm;
    records(k).theta = theta;
    records(k).qhat_bound = qhat;
    records(k).defect_bound_qhat = qhat;
    records(k).defect_bound_holds = boundValid && theta <= qhat*(1+1e-10);
    if ~boundValid
        records(k).defect_bound_status = "condition_invalid";
        records(k).bound_failure_reason = string(boundReason);
    elseif ~records(k).defect_bound_holds
        records(k).defect_bound_status = "observed_violation";
        records(k).bound_failure_reason = "observed_theta_exceeds_bound";
    else
        records(k).defect_bound_status = "verified";
    end
    records(k).theta_product = thetaProduct;
    records(k).qhat_product = qhatProduct;
    records(k).status = 'running';
    completed = k;
    if isfield(options,'show_progress') && options.show_progress
        fprintf('        Richardson %d: relres %.3e, eta %.3e, q %.3e\n', ...
            k,records(k).relative_residual,meta.eta_blk,qhat);
    end
    if records(k).relative_residual <= options.outer_tol
        status = 'converged'; records(k).status = status; break;
    end
end
if completed == 0
    records = repmat(record_template(),0,1);
elseif completed < options.outer_maxit
    records = records(1:completed);
elseif strcmp(status,'maximum_iterations')
    records(end).status = status;
end
result = struct('solution',u,'status',status,'iterations',completed, ...
    'relative_residual',norm(r)/r0norm,'history',struct2table(records), ...
    'block_history',stack_blocks(blockRecords,completed), ...
    'chi_upper_bound_used',chiUpperBound,'state',state);
end

function t = add_outer_iteration(blocks,k)
t = struct2table(blocks);
t.outer_iteration = repmat(k,height(t),1);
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
% Set FGMRES-only history fields to NaN.
record.mu_column = NaN;
record.mu = NaN;
record.guettel_gamma = NaN;
record.guettel_gamma_valid = false;
record.guettel_failure_reason = "";
record.defect_bound_qhat = NaN;
record.defect_bound_holds = false;
record.defect_bound_status = "not_evaluated";
record.bound_failure_reason = "";
record.krylov_storage = NaN;
record.outer_arnoldi_time = NaN;
record.outer_update_time = NaN;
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
