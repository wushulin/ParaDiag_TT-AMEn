function state = prepare_step_dst(problem,~)
%PREPARE_STEP_DST Precomputes the discrete-sine spectrum for the regular constant-coefficient cube.
if ~strcmp(problem.kind,'E1_regular_constant')
    error('CODE3:unsupported_solver_problem_pair', ...
        'DST is supported only for E1_regular_constant.');
end
N = problem.N;
lambda1 = 4/problem.h^2*sin((1:N)'*pi/(2*(N+1))).^2;
state.lambda3 = reshape(lambda1,[],1,1)+reshape(lambda1,1,[],1)+ ...
    reshape(lambda1,1,1,[]);
state.persistent_storage_entries = numel(state.lambda3)+numel(lambda1);
state.persistent_storage_bytes = 8*state.persistent_storage_entries;
state.factor_policy = 'spectral';
state.operator_diagnostics = basic_operator_diagnostics(problem);
state.success = true;
state.reason = 'ok';
end

function d = basic_operator_diagnostics(problem)
d = struct('compressed_rank',NaN,'mask_rank',NaN,'uncompressed_rank',NaN, ...
    'compression_mode','not_applicable','rounding_relative_tolerance',NaN, ...
    'embedding_sigma',NaN,'compressed_storage',0, ...
    'relative_frobenius_error',NaN,'hermitian_defect',NaN, ...
    'pd_margin_lower_bound',NaN, ...
    'restriction_identity_relative_frobenius_error',NaN, ...
    'restriction_action_relative_error',NaN);
if isfield(problem,'mpo_diagnostics'), d = problem.mpo_diagnostics; end
end
