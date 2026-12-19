function [problem,state] = prepare_preconditioner(problem,solver,options)
%PREPARE_PRECONDITIONER Prepare and store the selected block solver.
[state,~] = prepare_step_solver(problem,solver,options);
problem.preconditioner.(solver) = state;
end
