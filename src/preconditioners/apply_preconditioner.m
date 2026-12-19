function [z,meta,state] = apply_preconditioner(s,problem,state,options)
%APPLY_PRECONDITIONER Transform in time, solve the spatial blocks, and transform back.
% Each backend must pass the raw complex-shifted block-residual check before inverse transformation.
if ~state.success
    error('CODE3:UnpreparedStepSolver','Requested Step-(b) backend is unavailable.');
end
tTotal = tic;
G = time_transform(reshape(s,problem.Ns,problem.Nt),problem,'to_blocks');
forwardTime = toc(tTotal);
W = zeros(size(G),'like',G);
Rho = zeros(size(G),'like',G);
blocks = repmat(block_template(),problem.Nt,1);

for n = 1:problem.Nt
    if deadline_reached(options)
        z = [];
        meta = finish(false,'case_time_limit',blocks,G,Rho,state,toc(tTotal),forwardTime,0);
        return;
    end
    g = G(:,n);
    rhsNorm = norm(g);
    blocks(n).block_index = n;
    blocks(n).shift_a = problem.time.a(n);
    blocks(n).shift_b = problem.time.b(n);
    blocks(n).factor_policy = state.factor_policy;
    blocks(n).rhs_norm = rhsNorm;
    if all(g == 0)
        blocks(n).acceptance_scale = 0;
        blocks(n).acceptance_threshold = 0;
        blocks(n).supplied_rhs_scale = 0;
        blocks(n).rhs_scale_matches_norm = true;
        blocks(n).success = true;
        blocks(n).accepted = true;
        blocks(n).reason = 'zero_rhs';
        blocks(n).relative_residual = 0;
        blocks(n).true_residual_norm = 0;
        blocks(n).res_original_block = 0;
        blocks(n).eta_original_block = 0;
        continue;
    end
    rhsScale = rhsNorm;
    blocks(n).acceptance_threshold = options.block_tol*rhsNorm;
    [w,inner,state] = solve_step_block(g,n,problem,state,options,rhsScale);
    blocks(n) = merge_known(blocks(n),inner);
    if isfield(inner,'residual_vector')
        Rho(:,n) = inner.residual_vector;
    end
    if inner.success
        W(:,n) = w;
    end
    if ~blocks(n).success
        z = [];
        meta = finish(false,blocks(n).reason,blocks,G,Rho,state,toc(tTotal),forwardTime,0);
        return;
    end
end
tInverse = tic;
z = reshape(time_transform(W,problem,'from_blocks'),[],1);
inverseTime = toc(tInverse);
meta = finish(true,'ok',blocks,G,Rho,state,toc(tTotal),forwardTime,inverseTime);
if isfield(options,'capture_block_solutions') && options.capture_block_solutions
    meta.block_solutions=W;
    meta.block_right_hand_sides=G;
end
end

function yes = deadline_reached(options)
yes = isfield(options,'start_clock') && isfield(options,'deadline_seconds') && ...
    toc(options.start_clock)>=options.deadline_seconds;
end

function out = merge_known(out,in)
names = fieldnames(in);
for k=1:numel(names)
    if isfield(out,names{k}), out.(names{k})=in.(names{k}); end
end
end

function b = block_template()
b = struct('block_index',NaN,'shift_a',NaN,'shift_b',NaN, ...
    'success',false,'accepted',false,'reason','', ...
    'rhs_norm',NaN,'acceptance_scale',NaN,'acceptance_threshold',NaN, ...
    'supplied_rhs_scale',NaN,'rhs_scale_matches_norm',false, ...
    'relative_residual',NaN, ...
    'true_residual_norm',NaN,'internal_relative_residual',NaN, ...
    'internal_residual_norm',NaN,'operator_defect_relative',NaN, ...
    'operator_defect_norm',NaN,'accepted_amen_tolerance',NaN, ...
    'rhs_compression_defect_norm',NaN,'rhs_compression_defect_relative',NaN, ...
    'decomposition_defect',NaN, ...
    'res_amen_internal',NaN,'res_original_block',NaN, ...
    'eta_original_block',NaN,'res_operator_approximation',NaN, ...
    'solve_time',0,'block_total_time',0,'candidate_solve_time',NaN, ...
    'factor_setup_time',0,'krylov_time',0,'triangular_solve_time',0, ...
    'rhs_compression_time',0,'operator_assembly_time',0,'diagnostic_time',0, ...
    'residual_check_time',0,'backend_iterations',NaN, ...
    'sweeps',NaN,'amen_sweeps',NaN,'retries',0, ...
    'accepted_rank',NaN,'peak_trial_rank',NaN, ...
    'accepted_resource_level',NaN,'resource_levels',NaN, ...
    'rhs_storage',NaN,'accepted_solution_storage',NaN, ...
    'peak_trial_storage',NaN,'shifted_operator_storage',NaN, ...
    'operator_storage_entries',NaN,'factor_storage_entries',NaN, ...
    'shifted_operator_storage_bytes',NaN,'factor_storage_bytes',NaN, ...
    'tt_live_storage_bytes',NaN,'dense_certificate_bytes',NaN, ...
    'block_workspace_peak_bytes',NaN, ...
    'gmres_flag',NaN,'gmres_solution_iteration',NaN, ...
    'gmres_outer_iteration',NaN,'gmres_inner_iteration',NaN, ...
    'gmres_work_iterations',NaN,'gmres_relres',NaN, ...
    'gmres_resvec_length',NaN,'gmres_preconditioned_residual_norm',NaN, ...
    'factor_policy','not_applicable');
end

function meta = finish(success,reason,blocks,G,Rho,state,elapsed,forwardTime,inverseTime)
normalizer=max(norm(G(:)),realmin);
meta=struct('success',success,'reason',reason,'solver',state.solver,'blocks',blocks);
meta.eta_blk=norm(Rho(:))/normalizer;
meta.true_block_residual=norm(Rho(:));
meta.eta_internal=stacked(blocks,'internal_residual_norm')/normalizer;
meta.eta_op=stacked(blocks,'operator_defect_norm')/normalizer;
meta.max_true_block_residual=max([blocks.relative_residual],[],'omitnan');
meta.setup_time=state.setup_time;
meta.solve_time=elapsed;
meta.preconditioner_time=elapsed;
meta.step_solve_time=sum([blocks.block_total_time],'omitnan');
meta.block_total_time=meta.step_solve_time;
meta.candidate_solve_time=sum([blocks.candidate_solve_time],'omitnan');
meta.factor_setup_time=sum([blocks.factor_setup_time],'omitnan');
meta.krylov_time=sum([blocks.krylov_time],'omitnan');
meta.triangular_solve_time=sum([blocks.triangular_solve_time],'omitnan');
meta.diagnostic_time=sum([blocks.diagnostic_time],'omitnan');
meta.factor_build_count=nnz(ismember(string({blocks.factor_policy}), ...
    ["cached_new","streamed"]));
meta.residual_check_time=sum([blocks.residual_check_time],'omitnan');
meta.transform_time=forwardTime+inverseTime;
meta.persistent_storage_entries=state.persistent_storage_entries;
meta.persistent_storage_bytes=state.persistent_storage_bytes;
meta.factor_policy=state.factor_policy;
meta.cached_factor_count=field_or(state,'cached_factor_count',0);
meta.rhs_storage=max([blocks.rhs_storage],[],'omitnan');
meta.accepted_solution_storage=max([blocks.accepted_solution_storage],[],'omitnan');
meta.peak_trial_storage=max([blocks.peak_trial_storage],[],'omitnan');
meta.shifted_operator_peak_storage=max([blocks.shifted_operator_storage],[],'omitnan');
meta.full_block_workspace=3*numel(G);
meta.accepted_max_rank=max([blocks.accepted_rank],[],'omitnan');
meta.accepted_mean_rank=mean([blocks.accepted_rank],'omitnan');
meta.accepted_median_rank=median([blocks.accepted_rank],'omitnan');
meta.peak_trial_rank=max([blocks.peak_trial_rank],[],'omitnan');
meta.max_sweeps=max([blocks.sweeps],[],'omitnan');
meta.mean_sweeps=mean([blocks.sweeps],'omitnan');
meta.total_sweeps=sum([blocks.sweeps],'omitnan');
meta.retries=sum([blocks.retries],'omitnan');
meta.retry_blocks=nnz([blocks.retries]>0);
meta.highest_resource_blocks=0;
meta.block_count=numel(blocks);
meta.failed_blocks=nnz(~[blocks.success]);
% Serial block-workspace storage is the maximum over temporal modes.
% Summed solution-core sizes measure TT representation volume.
blockBytes=[blocks.block_workspace_peak_bytes];
blockBytes=blockBytes(isfinite(blockBytes));
if isempty(blockBytes)
    meta.step_b_block_workspace_peak_bytes=0;
else
    meta.step_b_block_workspace_peak_bytes=max(blockBytes);
end
accepted=logical([blocks.success]) & isfinite([blocks.accepted_solution_storage]);
if strcmp(state.solver,'ttamen') && any(accepted)
    acceptedStorage=[blocks(accepted).accepted_solution_storage];
    meta.tt_block_core_peak_bytes=16*max(acceptedStorage);
    meta.tt_block_core_volume_bytes=16*sum(acceptedStorage);
else
    meta.tt_block_core_peak_bytes=0;
    meta.tt_block_core_volume_bytes=0;
end
meta.transform_additional_peak_bytes=16*numel(G);
meta.step_b_shared_full_bytes=16*3*numel(G); % G, W and Rho
meta.step_b_additional_peak_bytes=meta.step_b_shared_full_bytes+ ...
    meta.step_b_block_workspace_peak_bytes;
meta.preconditioner_peak_storage=state.persistent_storage_entries+ ...
    max(0,meta.rhs_storage)+max(0,meta.peak_trial_storage)+ ...
    max(0,meta.shifted_operator_peak_storage)+meta.full_block_workspace;
meta.transform_workspace_peak_bytes=16*meta.full_block_workspace;
meta.factor_storage_persistent_bytes=field_or(state,'actual_persistent_factor_bytes', ...
    state.persistent_storage_bytes);
meta.factor_storage_peak_bytes=max([blocks.factor_storage_bytes],[],'omitnan');
if isempty(meta.factor_storage_peak_bytes) || ~isfinite(meta.factor_storage_peak_bytes)
    meta.factor_storage_peak_bytes=field_or(state,'actual_peak_factor_bytes',0);
end
meta.factor_storage_peak_bytes=max(meta.factor_storage_peak_bytes, ...
    field_or(state,'actual_peak_factor_bytes',0));
% Include persistent and streamed factors in the storage estimates.
meta.solver_transient_peak_bytes=meta.step_b_additional_peak_bytes;
meta.preconditioner_peak_storage_bytes=meta.factor_storage_persistent_bytes+ ...
    max(meta.transform_additional_peak_bytes,meta.step_b_additional_peak_bytes);
end

function value=stacked(blocks,field)
values=[blocks.(field)]; values=values(isfinite(values));
if isempty(values), value=NaN; else, value=norm(values); end
end

function value=field_or(s,name,fallback)
if isfield(s,name), value=s.(name); else, value=fallback; end
end
