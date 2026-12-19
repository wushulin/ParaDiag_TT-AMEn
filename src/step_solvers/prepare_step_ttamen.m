function state = prepare_step_ttamen(problem,options)
%PREPARE_STEP_TTAMEN Builds the spatial MPO required by the standard three-core TT-AMEn backend.
[state.H_mpo,state.operator_diagnostics] = build_spatial_mpo(problem,options);
state.I_mpo = tt_identity_mpo(problem.modes);
state.spatial_storage = tt_storage_count(state.H_mpo)+tt_storage_count(state.I_mpo);
state.coefficient_storage = 2*problem.Nt;
state.persistent_storage_entries = state.spatial_storage+state.coefficient_storage;
state.persistent_storage_bytes = 16*state.persistent_storage_entries;
state.factor_policy = 'not_applicable';
state.success = true;
state.reason = 'ok';
end
