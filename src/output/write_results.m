function write_results(results,cfg)
%WRITE_RESULTS Export residual-bound summaries and iteration histories.
done=results([results.completed]);
if isempty(done), return; end
summary=summary_structs_to_table([done.summary]);
summary.observed_order=nan(height(summary),1);
gridRows=find(summary.problem_kind=="E1_regular_constant" & ...
    summary.analysis_group=="grid" & summary.outer_solver=="fgmres");
[~,order]=sort(summary.N(gridRows)); gridRows=gridRows(order);
for k=2:numel(gridRows)
    previous=gridRows(k-1); current=gridRows(k);
    h0=1/(summary.N(previous)+1); h1=1/(summary.N(current)+1);
    summary.observed_order(current)=log(summary.pde_error_Linf_L2h(previous)/ ...
        summary.pde_error_Linf_L2h(current))/log(h0/h1);
end
writetable(summary,fullfile(cfg.output_dir,'summary.csv'));
save(fullfile(cfg.output_dir,'summary.mat'),'summary');

outer=table(); blocks=table(); operators=table();
for k=1:numel(done)
    if ~isempty(done(k).history)
        h=done(k).history;
        h.case_id=repmat(string(done(k).case_spec.id),height(h),1);
        h.run_id=repmat(string(done(k).summary.run_id),height(h),1);
        h.source_run_id=repmat(string(done(k).summary.source_run_id),height(h),1);
        h.case_random_seed=repmat(done(k).summary.case_random_seed,height(h),1);
        h.outer_solver=repmat(string(done(k).case_spec.outer_solver),height(h),1);
        h.step_solver=repmat(string(done(k).case_spec.step_solver),height(h),1);
        outer=[outer;h]; %#ok<AGROW>
    end
    if ~isempty(done(k).block_history)
        b=done(k).block_history;
        b.case_id=repmat(string(done(k).case_spec.id),height(b),1);
        b.run_id=repmat(string(done(k).summary.run_id),height(b),1);
        b.source_run_id=repmat(string(done(k).summary.source_run_id),height(b),1);
        b.case_random_seed=repmat(done(k).summary.case_random_seed,height(b),1);
        b.step_solver=repmat(string(done(k).case_spec.step_solver),height(b),1);
        blocks=[blocks;standardize_block_history(b)]; %#ok<AGROW>
    end
    if ~isempty(fieldnames(done(k).operator))
        op=struct2table(done(k).operator);
        op.case_id=string(done(k).case_spec.id);
        op.run_id=string(done(k).summary.run_id);
        op.source_run_id=string(done(k).summary.source_run_id);
        op.N=done(k).case_spec.N; op.Nt=done(k).case_spec.Nt;
        operators=[operators;op]; %#ok<AGROW>
    end
end
if ~isempty(outer)
    writetable(outer,fullfile(cfg.output_dir,'outer_history.csv'));
end
if ~isempty(blocks), writetable(blocks,fullfile(cfg.output_dir,'block_history.csv')); end
if ~isempty(operators), writetable(operators,fullfile(cfg.output_dir,'operator_summary.csv')); end
write_group(summary,'E1_regular_constant','example1_summary.csv',cfg);
write_group(summary,'E2_lprism_impulse','example2_summary.csv',cfg);
write_group(summary,'E3_variable_medium','example3_summary.csv',cfg);
end

function write_group(summary,kind,name,cfg)
use=summary.problem_kind==string(kind);
if any(use), writetable(summary(use,:),fullfile(cfg.output_dir,name)); end
end
