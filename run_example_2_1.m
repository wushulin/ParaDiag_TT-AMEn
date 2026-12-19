function outputDir=run_example_2_1(profile)
%RUN_EXAMPLE_2_1 Basic-wave timing followed by an untimed spatial TT diagnostic.
% PAPER uses the paper grid. SELFTEST uses a smaller grid.
arguments
 profile (1,:) char {mustBeMember(profile,{'paper','selftest'})} = 'paper'
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src'))); addpath(fullfile(root,'config'));
cfg=paper_settings('paper'); cfg.root=root; cfg=configure_tt_toolbox(cfg);
spec=cfg.example_2_1;
if strcmp(profile,'selftest'), spec.grid=spec.selftest_grid; end
priorThreads=maxNumCompThreads(spec.threads); priorRng=rng;
cleanup=onCleanup(@() restore_environment(priorThreads,priorRng));
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outputDir=fullfile(root,'results','example_2_1',[stamp '_' profile]); mkdir(outputDir);
[p,rhs]=make_case_problem(spec,cfg);
manifest=struct('schema_version',2,'collection','example_2_1','profile',profile, ...
 'status','running','created_at',char(datetime('now')), ...
 'problem_kind',p.kind,'problem',spec,'N',p.N,'Nt',p.Nt,'T',p.T,'alpha',p.alpha, ...
 'outer_tol',cfg.outer_tol,'eta_target',cfg.eta_base, ...
 'repetitions',cfg.comparison.repetitions,'warmup_repetitions',1, ...
 'seeds',cfg.comparison_random_seeds,'warmup_seed',cfg.warmup_random_seed, ...
 'threads',spec.threads,'matlab_release',version('-release'),'platform',computer, ...
 'hardware_id',hardware_id(),'tt_toolbox_version',cfg.tt_toolbox_version, ...
 'factor_policy','backslash_each_call','completed_repetitions',0, ...
 'timing_definition','backend preparation plus outer solve; excludes problem/RHS construction, diagnostics and output', ...
 'step_b_definition','matrix assembly, MATLAB A\g including factorization, original-block residual check', ...
 'diagnostic_input','all preconditioner applications in a separate untimed FGMRES solve', ...
 'figure_statistic','per-block normalized unfolding spectra, pointwise maximum over all modes', ...
 'dense_complex_bytes_per_entry',16);
protocol=struct('spec',spec,'outer_tol',cfg.outer_tol,'outer_maxit',cfg.outer_maxit_fgmres, ...
 'eta_target',cfg.eta_base,'seeds',cfg.comparison_random_seeds, ...
 'warmup_seed',cfg.warmup_random_seed,'repetitions',cfg.comparison.repetitions, ...
 'backend','sparse_backslash_v1','problem_definition','polynomial_displacement_zero_velocity_v1');
payload=unicode2native(jsonencode(protocol),'UTF-8');
digest=java.security.MessageDigest.getInstance('SHA-256');
manifest.config_hash=lower(reshape(dec2hex(typecast(digest.digest(payload),'uint8'),2).',1,[]));
write_json(fullfile(outputDir,'run_manifest.json'),manifest);
raw=table(); histories=cell(1,cfg.comparison.repetitions); blocks=histories;
try
 for rep=0:cfg.comparison.repetitions
  if rep==0, seed=cfg.warmup_random_seed; else, seed=cfg.comparison_random_seeds(rep); end
  rng(seed,'twister');
  c=struct('outer_solver','fgmres','eta_target',cfg.eta_base);
  options=solver_options(c,cfg,tic);
  [state,meta]=prepare_step_solver(p,spec.step_solver,options.preconditioner);
  assert(state.success,state.reason);
  clk=tic; result=right_fgmres(p,rhs.b,state,options);
  total=toc(clk)+meta.setup_time_seconds;
  assert(any(strcmp(result.status,{'converged','happy_breakdown'})),result.status);
  assert(result.relative_residual<=cfg.outer_tol);
  assert(all(result.block_history.accepted==1));
  if rep>0
   raw=[raw;table(p.N,p.Nt,rep,total,sum(result.history.step_b_time),result.iterations, ...
    result.relative_residual,max(result.block_history.relative_residual), ...
    'VariableNames',{'N','Nt','repeat','total_seconds','block_seconds','iterations','relres','max_block_relres'})]; %#ok<AGROW>
   histories{rep}=result.history; blocks{rep}=result.block_history;
   writetable(raw,fullfile(outputDir,'raw_runs.csv'));
   writetable(result.history,fullfile(outputDir,sprintf('outer_repeat%d.csv',rep)));
   writetable(result.block_history,fullfile(outputDir,sprintf('blocks_repeat%d.csv',rep)));
   manifest.completed_repetitions=rep;
   save(fullfile(outputDir,'results.mat'),'cfg','spec','p','raw','histories','blocks','manifest','-v7.3');
   write_json(fullfile(outputDir,'run_manifest.json'),manifest);
  end
  fprintf('Example 2.1 %s repeat %d: total %.6f, Step-(b) %.6f, iterations %d, residual %.3e\n', ...
   profile,rep,total,sum(result.history.step_b_time),result.iterations,result.relative_residual);
 end
 stats=record_example_2_1_diagnostics(p,rhs,cfg,outputDir);
 assert(all(raw.iterations==stats.outer_iterations));
 manifest.diagnostic_iterations=stats.outer_iterations;
 manifest.status='computed'; write_json(fullfile(outputDir,'run_manifest.json'),manifest);
 build_example_2_1_outputs(outputDir);
 manifest.status='completed'; write_json(fullfile(outputDir,'run_manifest.json'),manifest);
 save(fullfile(outputDir,'results.mat'),'manifest','-append');
 fprintf('Example 2.1 completed: %s\n',outputDir);
catch ME
 manifest.status='failed'; manifest.error=ME.message;
 write_json(fullfile(outputDir,'run_manifest.json'),manifest); rethrow(ME);
end
end

function [p,rhs]=make_case_problem(spec,cfg)
c=struct('problem_kind','M0_basic_wave','N',spec.grid(1),'Nt',spec.grid(2),'alpha',spec.alpha);
p=make_problem(c,cfg); rhs=build_rhs(p);
end

function restore_environment(threads,state)
maxNumCompThreads(threads); rng(state);
end

function write_json(path,payload)
fid=fopen(path,'w','n','UTF-8'); assert(fid>=0,'Cannot write manifest.');
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(payload,'PrettyPrint',true));
end
