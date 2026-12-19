function [cases,counts]=build_paper_comparison_cases(cfg)
%BUILD_PAPER_COMPARISON_CASES Natural-baseline registry for the three paper examples.
pool=build_comparison_cases('paper',cfg);
use=false(size(pool));
kinds=fieldnames(cfg.direct.methods);
poolKeys=arrayfun(@(c)sprintf('%d_%d',c.N,c.Nt),pool, ...
    'UniformOutput',false);
for p=1:numel(kinds)
    kind=kinds{p}; grids=cfg.direct.grids.(kind);
    gridKeys=arrayfun(@(k)sprintf('%d_%d',grids(k,1),grids(k,2)), ...
        1:size(grids,1),'UniformOutput',false);
    use=use | (strcmp({pool.problem_kind}',kind) & ...
        ismember({pool.step_solver}',cfg.direct.methods.(kind)) & ...
        ismember(poolKeys,gridKeys));
end
cases=pool(use);
counts=arrayfun(@(c)repetitions_for(c,cfg),cases);

% Add one Richardson run for the residual-bound diagnostic.
theory=build_cases('paper',cfg);
theoryUse=strcmp({theory.problem_kind},'E1_regular_constant') & ...
    strcmp({theory.outer_solver},'richardson') & [theory.N]==63 & ...
    [theory.Nt]==64;
if nnz(theoryUse)~=1
    error('CODE3:DirectTheoryCase', ...
        'Expected one E1 Richardson theory case at (63,64).');
end
cases=[cases(:);theory(theoryUse)];
counts=[counts(:);1];
end

function n=repetitions_for(c,cfg)
if c.N>=48, n=cfg.comparison.long_case_repetitions;
else, n=cfg.comparison.repetitions; end
end
