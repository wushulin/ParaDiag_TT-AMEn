function [H_mpo, diagnostics] = build_spatial_mpo(problem,~)
%BUILD_SPATIAL_MPO Builds a shared spatial MPO for the three examples from separated Kronecker terms.
% Regular problems retain the exact separated sum; the L-shaped mask is rounded only to machine precision.
if isempty(problem.tt_terms)
    error('TTAMEN:MissingTerms', 'No separated spatial terms were supplied.');
end
t0 = tic;
Hbase = [];
for q = 1:size(problem.tt_terms, 1)
    term = problem.tt_terms{q, 2} * tt_kron_factors(problem.tt_terms{q, 1});
    if isempty(Hbase), Hbase = term; else, Hbase = Hbase + term; end
end

if isfield(problem,'tt_projector_terms') && ~isempty(problem.tt_projector_terms)
    M = [];
    for q = 1:size(problem.tt_projector_terms, 1)
        term = problem.tt_projector_terms{q, 2} * ...
            tt_kron_factors(problem.tt_projector_terms{q, 1});
        if isempty(M), M = term; else, M = M + term; end
    end
    I = tt_identity_mpo(problem.modes);
    H_exact = M*Hbase*M + problem.lshape_c*(I-M);
    H_exact = 0.5*(H_exact + H_exact');
else
    M = [];
    H_exact = Hbase;
end

diagnostics = operator_diagnostics_template(problem);
diagnostics.uncompressed_rank = max(H_exact.r);
diagnostics.uncompressed_storage = tt_storage_count(H_exact);
diagnostics.mask_rank = 1;
if ~isempty(M), diagnostics.mask_rank = max(M.r); end
diagnostics.embedding_sigma = NaN;
diagnostics.restriction_identity_relative_frobenius_error = 0;
diagnostics.restriction_action_relative_error = 0;

if isempty(M)
    H_mpo = H_exact;
    diagnostics.compression_mode = "exact_no_rounding";
else
    diagnostics.embedding_sigma = problem.lshape_c;
    diagnostics.rounding_relative_tolerance = 100*eps;
    restricted = problem.restriction*problem.H_embedded*problem.embedding;
    diagnostics.restriction_identity_relative_frobenius_error = ...
        norm(restricted-problem.H,'fro')/max(norm(problem.H,'fro'),realmin);
    probe = sin((1:problem.N_active)'*sqrt(2));
    directAction = problem.H*probe;
    embeddedAction = problem.restriction*problem.H_embedded*problem.embedding*probe;
    diagnostics.restriction_action_relative_error = ...
        norm(directAction-embeddedAction)/max(norm(directAction),realmin);

    H_mpo = round(H_exact,diagnostics.rounding_relative_tolerance,max(H_exact.r));
    H_mpo = 0.5*(H_mpo+H_mpo');
    H_mpo = round(H_mpo,diagnostics.rounding_relative_tolerance,max(H_exact.r));
    H_mpo = 0.5*(H_mpo+H_mpo');
    actualError = norm(H_exact-H_mpo);
    diagnostics.compression_mode = "machine_precision_rounding";
    diagnostics.actual_abs_frobenius_error = actualError;
    diagnostics.relative_frobenius_error = actualError/max(norm(H_exact),realmin);
    diagnostics.pd_margin_lower_bound = problem.lambda_lower_bound-actualError;
    diagnostics.compression_changed_operator = ...
        actualError > 100*eps*max(norm(H_exact),1);
end
diagnostics.hermitian_defect = norm(H_mpo-H_mpo')/max(norm(H_mpo),realmin);
diagnostics.compressed_rank = max(H_mpo.r);
diagnostics.compressed_storage = tt_storage_count(H_mpo);
diagnostics.setup_time = toc(t0);
end

function d = operator_diagnostics_template(problem)
d = struct('compression_mode',"none",'active_dof',problem.Ns, ...
    'background_dof',prod(problem.modes),'lambda_lower_bound',NaN, ...
    'mask_rank',NaN,'uncompressed_rank',NaN,'compressed_rank',NaN, ...
    'uncompressed_storage',NaN,'compressed_storage',NaN, ...
    'target_abs_frobenius_error',0,'actual_abs_frobenius_error',0, ...
    'relative_frobenius_error',0,'pd_margin_lower_bound',NaN, ...
    'hermitian_defect',NaN, ...
    'compression_changed_operator',false, ...
    'compression_relative_tolerance',0,'compression_attempts',0, ...
    'rounding_relative_tolerance',0,'embedding_sigma',NaN, ...
    'restriction_identity_relative_frobenius_error',NaN, ...
    'restriction_action_relative_error',NaN, ...
    'setup_time',0);
if isfield(problem,'lambda_lower_bound')
    d.lambda_lower_bound = problem.lambda_lower_bound;
    d.pd_margin_lower_bound = problem.lambda_lower_bound;
end
end
