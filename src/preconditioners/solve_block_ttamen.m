function [wActive,meta] = solve_block_ttamen( ...
        gActive,problem,state,blockIndex,options,rhsScale)
%SOLVE_BLOCK_TTAMEN Solves a complex-shifted block with TT-AMEn and checks its raw-matrix residual.
% The three retries for one block reuse the previous candidate; distinct time modes and outer directions
% start from zero TT guesses. Internal residuals, MPO-action defects, and raw block residuals are recorded separately.

tRhs=tic;
if ~isempty(problem.embedding)
    gInner = problem.embedding*gActive;
else
    gInner = gActive;
end
gTT = tt_tensor(gInner,options.tt.rhs_tol,problem.modes);
rhsCompressionTime=toc(tRhs);
diagnosticsEnabled=isfield(options,'diagnostics') && ...
    isfield(options.diagnostics,'residual_decomposition') && ...
    options.diagnostics.residual_decomposition;
gCompressedFull=[];
if diagnosticsEnabled
    gCompressedFull=full(gTT); gCompressedFull=gCompressedFull(:);
end
a = state.a(blockIndex); b = state.b(blockIndex);
tOperator=tic;
A = a*state.I_mpo+b*state.H_mpo;
if diagnosticsEnabled && isfield(options.diagnostics,'mpo_relative_perturbation') && ...
        options.diagnostics.mpo_relative_perturbation~=0
    A=A+options.diagnostics.mpo_relative_perturbation*b*state.H_mpo;
end
operatorAssemblyTime=toc(tOperator);
x0 = 0*gTT;
wActive = [];
meta = meta_template(A,gTT);
meta.rhs_compression_time=rhsCompressionTime;
meta.operator_assembly_time=operatorAssemblyTime;
meta.rhs_norm = norm(gActive);
meta.acceptance_scale = meta.rhs_norm;
meta.acceptance_threshold = options.block_tol*meta.acceptance_scale;

ntry = numel(options.tt.amen_tol);
meta.resource_levels = ntry;
if numel(options.tt.nswp) ~= ntry || numel(options.tt.rmax) ~= ntry
    error('TTAMEN:RetrySchedule', ...
        'amen_tol, nswp, and rmax must have equal lengths.');
end

for attempt = 1:ntry
    meta.retries = attempt-1;
    try
        candidateClock=tic;
        [candidate,testdata] = call_amen_solver(A,gTT, ...
            options.tt.amen_tol(attempt),x0,options.tt.nswp(attempt), ...
            options.tt.rmax(attempt),options);
        meta.candidate_solve_time=meta.candidate_solve_time+toc(candidateClock);
        clear candidateClock
        x0 = candidate;
        attemptSweeps = tt_sweep_count(testdata);
        candidateRank = max(candidate.r);
        candidateStorage = tt_storage_count(candidate);
        meta.tt_live_storage_bytes = max(meta.tt_live_storage_bytes, ...
            16*(meta.shifted_operator_storage+meta.rhs_storage+candidateStorage));
        meta.sweeps = meta.sweeps+attemptSweeps;
        meta.max_attempt_sweeps = max(meta.max_attempt_sweeps,attemptSweeps);
        meta.peak_trial_rank = max(meta.peak_trial_rank,candidateRank);
        meta.peak_trial_storage = max(meta.peak_trial_storage,candidateStorage);
        meta.accepted_amen_tolerance = options.tt.amen_tol(attempt);

        inner = full(candidate); inner = inner(:);
        if ~isempty(problem.restriction)
            wActive = problem.restriction*inner;
        else
            wActive = inner;
        end
        certificate = check_original_block(gActive,wActive,problem, ...
            blockIndex,options,rhsScale);
        meta.residual_check_time=meta.residual_check_time+ ...
            certificate.residual_check_time;
        denseEntries=numel(gInner)+numel(inner)+numel(wActive)+ ...
            numel(certificate.residual_vector);
        if diagnosticsEnabled
            diagnosticClock=tic;
            approximateActionFull=full(A*candidate);
            approximateActionFull=approximateActionFull(:);
            if ~isempty(problem.restriction)
                gCompressedComparable=problem.restriction*gCompressedFull;
                approximateAction=problem.restriction*approximateActionFull;
            else
                gCompressedComparable=gCompressedFull;
                approximateAction=approximateActionFull;
            end
            internalResidual=gCompressedComparable-approximateAction;
            rhsCompressionDefect=gActive-gCompressedComparable;
            originalAction=gActive-certificate.residual_vector;
            operatorDefect=approximateAction-originalAction;
            reconstructedResidual=rhsCompressionDefect+internalResidual+operatorDefect;
            meta.internal_residual_norm=norm(internalResidual);
            meta.internal_relative_residual= ...
                meta.internal_residual_norm/max(norm(gActive),realmin);
            meta.rhs_compression_defect_norm=norm(rhsCompressionDefect);
            meta.rhs_compression_defect_relative= ...
                meta.rhs_compression_defect_norm/max(norm(gActive),realmin);
            meta.operator_defect_norm=norm(operatorDefect);
            meta.operator_defect_relative= ...
                meta.operator_defect_norm/max(norm(gActive),realmin);
            meta.res_amen_internal=meta.internal_residual_norm;
            meta.res_operator_approximation=meta.operator_defect_norm;
            meta.decomposition_defect=norm( ...
                certificate.residual_vector-reconstructedResidual)/ ...
                max(norm(certificate.residual_vector),realmin);
            denseEntries=denseEntries+numel(gCompressedFull)+ ...
                numel(approximateActionFull)+numel(gCompressedComparable)+ ...
                numel(approximateAction)+numel(internalResidual)+ ...
                numel(rhsCompressionDefect)+numel(originalAction)+ ...
                numel(operatorDefect)+numel(reconstructedResidual);
            meta.diagnostic_time=meta.diagnostic_time+toc(diagnosticClock);
        end
        meta.dense_certificate_bytes = max(meta.dense_certificate_bytes, ...
            16*denseEntries);
        meta.block_workspace_peak_bytes = max(meta.block_workspace_peak_bytes, ...
            meta.tt_live_storage_bytes+meta.dense_certificate_bytes);
        meta.relative_residual = certificate.relative_residual;
        meta.true_residual_norm = certificate.true_residual_norm;
        meta.res_original_block = certificate.res_original_block;
        meta.eta_original_block = certificate.eta_original_block;
        meta.residual_vector = certificate.residual_vector;
        meta.acceptance_scale = certificate.acceptance_scale;
        meta.acceptance_threshold = certificate.acceptance_threshold;
        meta.supplied_rhs_scale = certificate.supplied_rhs_scale;
        meta.rhs_scale_matches_norm = certificate.rhs_scale_matches_norm;
        meta.accepted_resource_level = attempt;

        if certificate.accepted
            meta.success = true;
            meta.reason = 'ok';
            meta.accepted_rank = candidateRank;
            meta.accepted_solution_storage = candidateStorage;
            meta.solve_time=meta.candidate_solve_time;
            return;
        end
        if candidateRank >= options.tt.rmax(attempt)
            meta.reason = 'rank_cap_before_true_residual';
        elseif attemptSweeps >= options.tt.nswp(attempt)
            meta.reason = 'sweep_cap_before_true_residual';
        else
            meta.reason = 'original_block_residual_failed';
        end
    catch exception
        if exist('candidateClock','var')
            meta.candidate_solve_time=meta.candidate_solve_time+toc(candidateClock);
            clear candidateClock
        end
        meta.reason = ['amen_exception:' exception.identifier];
    end
end
meta.solve_time=meta.candidate_solve_time;
end

function meta = meta_template(A,gTT)
meta = struct('success',false,'reason','not_started','retries',0, ...
    'accepted_rank',NaN,'peak_trial_rank',0,'sweeps',0, ...
    'max_attempt_sweeps',0,'shifted_operator_storage',tt_storage_count(A), ...
    'rhs_storage',tt_storage_count(gTT),'accepted_solution_storage',0, ...
    'peak_trial_storage',0,'relative_residual',Inf, ...
    'true_residual_norm',Inf,'internal_relative_residual',NaN, ...
    'internal_residual_norm',NaN,'operator_defect_relative',NaN, ...
    'operator_defect_norm',NaN,'accepted_amen_tolerance',NaN, ...
    'rhs_compression_defect_norm',NaN,'rhs_compression_defect_relative',NaN, ...
    'res_amen_internal',NaN,'res_original_block',Inf, ...
    'eta_original_block',Inf,'res_operator_approximation',NaN, ...
    'decomposition_defect',NaN, ...
    'residual_check_time',0,'accepted_resource_level',NaN, ...
    'resource_levels',NaN,'solve_time',0,'rhs_norm',NaN, ...
    'acceptance_scale',NaN,'acceptance_threshold',NaN, ...
    'supplied_rhs_scale',NaN,'rhs_scale_matches_norm',false);
meta.candidate_solve_time=0;
meta.factor_setup_time=0;
meta.krylov_time=0;
meta.triangular_solve_time=0;
meta.rhs_compression_time=0;
meta.operator_assembly_time=0;
meta.diagnostic_time=0;
meta.tt_live_storage_bytes = 0;
meta.dense_certificate_bytes = 0;
meta.block_workspace_peak_bytes = 0;
end
