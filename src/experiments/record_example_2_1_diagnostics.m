function stats=record_example_2_1_diagnostics(p,rhs,cfg,outputDir)
%RECORD_EXAMPLE_2_1_DIAGNOSTICS Capture actual blocks during an untimed FGMRES solve.
c=struct('outer_solver','fgmres','eta_target',cfg.eta_base);
options=solver_options(c,cfg,tic); options.show_progress=false;
options.preconditioner.capture_block_solutions=true;
[state,~]=prepare_step_solver(p,cfg.example_2_1.step_solver,options.preconditioner);
assert(state.success,state.reason);
trace=right_fgmres(p,rhs.b,state,options);
assert(any(strcmp(trace.status,{'converged','happy_breakdown'})));
assert(trace.relative_residual<=cfg.outer_tol);
assert(numel(trace.block_solutions)==trace.iterations);
records=table(); spectra=table(); ranks=table(); summaries=cell(1,trace.iterations);
for j=1:trace.iterations
 W=trace.block_solutions{j}; G=trace.block_right_hand_sides{j};
 d=analyze_block_compressibility(p,W,cfg.example_2_1.tt_svd_tolerance,j);
 residuals=zeros(p.Nt,1);
 for n=1:p.Nt
  residual=G(:,n)-(p.time.a(n)*W(:,n)+p.time.b(n)*(p.H*W(:,n)));
  residuals(n)=norm(residual)/max(norm(G(:,n)),realmin);
 end
 assert(all(residuals<=cfg.eta_base));
 d.records.direct_block_relres=residuals;
 d.summary.max_direct_block_relres=max(residuals);
 records=[records;d.records]; spectra=[spectra;d.spectra]; ranks=[ranks;d.ranks]; %#ok<AGROW>
 summaries{j}=d.summary;
end
stats=struct('schema_version',2,'N',p.N,'Nt',p.Nt,'outer_iterations',trace.iterations, ...
 'tt_svd_tolerance',cfg.example_2_1.tt_svd_tolerance,'iterations',[summaries{:}]);
writetable(records,fullfile(outputDir,'block_compression.csv'));
writetable(spectra,fullfile(outputDir,'spatial_unfolding_spectra.csv'));
writetable(ranks,fullfile(outputDir,'spatial_tt_ranks.csv'));
writetable(struct2table(stats.iterations),fullfile(outputDir,'compression_by_iteration.csv'));
fid=fopen(fullfile(outputDir,'compression_summary.json'),'w','n','UTF-8');
assert(fid>=0); cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(stats,'PrettyPrint',true)); clear cleanup
save(fullfile(outputDir,'block_solutions.mat'),'trace','p','-v7.3');
end
