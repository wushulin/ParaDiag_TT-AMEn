function plan=build_backend_warmup_plan(cases,cfg,enabled)
%BUILD_BACKEND_WARMUP_PLAN One untimed smallest-grid call per used backend.
% Use a separate solver state for each untimed warm-up.
arguments
    cases struct
    cfg (1,1) struct
    enabled (1,1) logical = true
end
if ~enabled || cfg.comparison.warmup_repetitions==0 || isempty(cases)
    plan=repmat(struct('case_spec',struct()),0,1);
    return
end
expected='once_per_backend_smallest_registered_grid';
if ~strcmp(cfg.comparison.warmup_strategy,expected)
    error('CODE3:WarmupStrategy','Unsupported warmup strategy: %s.', ...
        cfg.comparison.warmup_strategy);
end
backends=unique({cases.step_solver},'stable');
count=numel(backends)*cfg.comparison.warmup_repetitions;
plan=repmat(struct('case_spec',struct()),count,1);
cursor=0;
for k=1:numel(backends)
    candidates=find(strcmp({cases.step_solver},backends{k}));
    work=arrayfun(@(q)double(cases(q).N)^3*double(cases(q).Nt),candidates);
    [~,localIndex]=min(work);
    selected=cases(candidates(localIndex));
    for warmupId=1:cfg.comparison.warmup_repetitions
        cursor=cursor+1;
        warmCase=selected;
        warmCase.case_random_seed=cfg.warmup_random_seed;
        plan(cursor).case_spec=warmCase;
    end
end
end
