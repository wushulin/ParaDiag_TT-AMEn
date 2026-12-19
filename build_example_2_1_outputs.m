function summary=build_example_2_1_outputs(runDir)
%BUILD_EXAMPLE_2_1_OUTPUTS Validate one completed run and export its statistics.
root=fileparts(mfilename('fullpath'));
manifest=jsondecode(fileread(fullfile(runDir,'run_manifest.json')));
assert(ismember(manifest.status,{'computed','completed'}),'Example 2.1 is incomplete.');
r=readtable(fullfile(runDir,'raw_runs.csv'));
assert(height(r)==manifest.repetitions && isequal(r.repeat,(1:manifest.repetitions)'));
assert(all(r.N==manifest.N) && all(r.Nt==manifest.Nt));
assert(all(r.relres<=manifest.outer_tol) && all(r.max_block_relres<=manifest.eta_target));
assert(all(r.total_seconds>=r.block_seconds) && all(r.block_seconds>=0));
stats=jsondecode(fileread(fullfile(runDir,'compression_summary.json')));
blocks=readtable(fullfile(runDir,'block_compression.csv'));
ranks=readtable(fullfile(runDir,'spatial_tt_ranks.csv'));
spectra=readtable(fullfile(runDir,'spatial_unfolding_spectra.csv'));
assert(stats.schema_version==2 && stats.N==manifest.N && stats.Nt==manifest.Nt);
assert(all(r.iterations==stats.outer_iterations));
assert(stats.outer_iterations==manifest.diagnostic_iterations);
assert(numel(stats.iterations)==stats.outer_iterations);
assert(stats.tt_svd_tolerance==manifest.problem.tt_svd_tolerance);
assert(height(blocks)==manifest.Nt*stats.outer_iterations);
assert(height(ranks)==height(blocks));
assert(height(spectra)==manifest.N*manifest.Nt*stats.outer_iterations);
assert(all(blocks.direct_block_relres<=manifest.eta_target));
assert(all(blocks.relative_compression_error<=stats.tt_svd_tolerance*(1+1e-8)));
for j=1:stats.outer_iterations
 t=blocks(blocks.outer_iteration==j,:); q=ranks(ranks.outer_iteration==j,:);
 z=stats.iterations(j);
 assert(z.outer_iteration==j && z.max_relative_error<=stats.tt_svd_tolerance*(1+1e-8));
 assert(height(t)==manifest.Nt && isequal(t.block,(1:manifest.Nt)'));
 assert(height(q)==manifest.Nt && isequal(q.block,t.block));
 assert(z.tt_core_bytes==16*sum(t.tt_entries));
 assert(z.dense_bytes==16*manifest.N^3*manifest.Nt);
 assert(abs(z.storage_percent-100*z.tt_core_bytes/z.dense_bytes)<1e-10);
 assert(z.max_rank==max(t.max_tt_rank));
 assert(all(t.max_tt_rank==max(q{:,{'rank_1','rank_2'}},[],2)));
 assert(all(q.rank_1>=1 & q.rank_1<=manifest.N & q.rank_2>=1 & q.rank_2<=manifest.N));
 assert(all(t.tt_entries==manifest.N*(q.rank_1+q.rank_1.*q.rank_2+q.rank_2)));
 assert(isequal(t.relative_compression_error,q.relative_compression_error));
 assert(abs(z.max_relative_error-max(t.relative_compression_error))<1e-14);
 assert(abs(z.max_direct_block_relres-max(t.direct_block_relres))<1e-14);
 u=spectra(spectra.outer_iteration==j,:);
 assert(height(u)==manifest.N*manifest.Nt);
 for n=1:manifest.Nt
  v=u(u.block==n,:);
  assert(isequal(v.singular_index,(1:manifest.N)'));
  values=v{:,{'unfolding_1_normalized','unfolding_2_normalized'}};
  assert(all(isfinite(values),'all') && all(values>=0 & values<=1+1e-12,'all'));
  assert(all(diff(values)<=1e-12,'all'));
  if t.solution_norm(n)>0, assert(all(abs(values(1,:)-1)<1e-12)); end
 end
end
total=median(r.total_seconds); block=median(r.block_seconds);
summary=table(manifest.N,manifest.Nt,total,block,100*block/total, ...
 min(r.total_seconds),max(r.total_seconds),max(r.relres),max(r.max_block_relres), ...
 'VariableNames',{'N','Nt','total_median','block_median','block_percent','total_min','total_max','max_relres','max_block_relres'});
writetable(summary,fullfile(runDir,'summary.csv'));
plot_figure_2_1(runDir,fullfile(runDir,'figures'));
% A selftest never replaces the named paper-facing files.
if strcmp(manifest.profile,'paper')
 tables=fullfile(root,'results','paper_tables'); figures=fullfile(root,'results','paper_figures');
 if ~isfolder(tables), mkdir(tables); end
 if ~isfolder(figures), mkdir(figures); end
 writetable(summary,fullfile(tables,'example_2_1_timing.csv'));
 for name={'spatial_unfolding_spectra.csv','spatial_tt_ranks.csv','compression_by_iteration.csv','compression_summary.json'}
  copyfile(fullfile(runDir,name{1}),fullfile(tables,['example_2_1_' name{1}]));
 end
 for ext={'pdf','png'}
  name=['figure_2_1_motivation_tt.' ext{1}];
  copyfile(fullfile(runDir,'figures',name),fullfile(figures,name));
 end
 provenance=struct('source_run',runDir,'config_hash',manifest.config_hash, ...
  'profile','paper','factor_policy',manifest.factor_policy);
 fid=fopen(fullfile(tables,'example_2_1_output_manifest.json'),'w','n','UTF-8');
 assert(fid>=0); cleanup=onCleanup(@() fclose(fid));
 fprintf(fid,'%s',jsonencode(provenance,'PrettyPrint',true));
end
disp(summary);
end
