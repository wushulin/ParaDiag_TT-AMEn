function b=standardize_block_history(b)
%STANDARDIZE_BLOCK_HISTORY Adds backend-consistent column names for reported outputs.
if ~ismember('candidate_solve_time',b.Properties.VariableNames)
    b.candidate_solve_time=b.solve_time;
end
if ~ismember('block_total_time',b.Properties.VariableNames)
    b.block_total_time=b.solve_time+b.residual_check_time;
end
for name={'factor_setup_time','krylov_time','diagnostic_time'}
    if ~ismember(name{1},b.Properties.VariableNames)
        b.(name{1})=nan(height(b),1);
    end
end
b.solve_time_seconds=b.candidate_solve_time;
b.block_total_time_seconds=b.block_total_time;
b.candidate_solve_time_seconds=b.candidate_solve_time;
b.factor_setup_time_seconds=b.factor_setup_time;
b.krylov_time_seconds=b.krylov_time;
b.diagnostic_time_seconds=b.diagnostic_time;
b.residual_check_time_seconds=b.residual_check_time;
b.amen_sweeps=b.sweeps;
b.rhs_storage_entries=b.rhs_storage;
b.solution_storage_entries=b.accepted_solution_storage;
b.operator_storage_entries=b.shifted_operator_storage;
if ~ismember('factor_storage_entries',b.Properties.VariableNames)
    b.factor_storage_entries=nan(height(b),1);
end
if ~ismember('backend_iterations',b.Properties.VariableNames)
    b.backend_iterations=nan(height(b),1);
end
if ~ismember('gmres_flag',b.Properties.VariableNames)
    b.gmres_flag=nan(height(b),1);
end
if ~ismember('factor_policy',b.Properties.VariableNames)
    b.factor_policy=repmat("not_applicable",height(b),1);
end
end
