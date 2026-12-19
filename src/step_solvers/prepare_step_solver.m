function [state,meta] = prepare_step_solver(problem,solverName,options)
%PREPARE_STEP_SOLVER Prepare the selected spatial block solver.
arguments
    problem struct
    solverName (1,:) char {mustBeMember(solverName, ...
        {'ttamen','dst','sparse_direct','sparse_iterative','sparse_backslash'})}
    options struct
end

t0 = tic;
try
    switch solverName
        case 'sparse_backslash'
            state = prepare_step_backslash(problem);
        case 'ttamen'
            state = prepare_step_ttamen(problem,options);
        case 'dst'
            state = prepare_step_dst(problem,options);
        case 'sparse_direct'
            state = prepare_step_classical(problem,solverName,options);
        case 'sparse_iterative'
            state = prepare_step_iterative(problem,options);
    end
    if ~isfield(state,'success'), state.success = true; end
    if ~isfield(state,'reason'), state.reason = 'ok'; end
catch exception
    reason=exception.identifier;
    if strcmp(exception.identifier,'CODE3:unsupported_solver_problem_pair')
        reason='unsupported_solver_problem_pair';
    end
    state = struct('success',false,'reason',exception.identifier, ...
        'message',exception.message,'persistent_storage_entries',0, ...
        'persistent_storage_bytes',0,'factor_policy','none', ...
        'failure_reason',reason);
    state.reason=reason;
end
state.solver = solverName;
state.a = problem.time.a;
state.b = problem.time.b;
state.setup_time = toc(t0);
meta = struct('solver',solverName,'success',state.success, ...
    'reason',state.reason,'setup_time_seconds',state.setup_time, ...
    'factor_policy',field_or(state,'factor_policy','none'), ...
    'persistent_storage_entries',field_or(state,'persistent_storage_entries',0), ...
    'persistent_storage_bytes',field_or(state,'persistent_storage_bytes',0));
resourceFields = {'resource_estimator','symbolic_factor_entries', ...
    'estimated_single_factor_entries','estimated_single_factor_bytes', ...
    'estimated_cache_bytes','available_memory_bytes', ...
    'admissible_single_factor_bytes','admissible_cache_bytes', ...
    'actual_peak_factor_entries','actual_peak_factor_bytes', ...
    'actual_persistent_factor_entries','actual_persistent_factor_bytes', ...
    'cached_factor_count', ...
    'failure_reason'};
for k=1:numel(resourceFields)
    name=resourceFields{k};
    meta.(name)=field_or(state,name,numeric_or_text_default(name));
end
end

function value = field_or(s,name,fallback)
if isfield(s,name), value = s.(name); else, value = fallback; end
end

function value=numeric_or_text_default(name)
if any(strcmp(name,{'resource_estimator','failure_reason'}))
    value='';
else
    value=NaN;
end
end
