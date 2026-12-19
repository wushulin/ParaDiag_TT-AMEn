function [cases,counts]=build_example_cases(example,cfg)
%BUILD_EXAMPLE_CASES Build one independent E1, E2, or E3 paper group.
arguments
    example (1,:) char
    cfg struct
end

labels=struct('e1','E1_regular_constant', ...
    'e2','E2_lprism_impulse', ...
    'e3','E3_variable_medium');
key=lower(example);
if ~ismember(key,{'e1','e2','e3'})
    error('CODE3:InvalidExample','Example must be E1, E2, or E3.');
end
kind=labels.(key);
[registered,registeredCounts]=build_paper_comparison_cases(cfg);
use=strcmp({registered.problem_kind},kind) & ...
    strcmp({registered.outer_solver},'fgmres');
cases=registered(use);
counts=registeredCounts(use);

expectedCaseCounts=struct('e1',8,'e2',8,'e3',6);
expectedRunCounts=struct('e1',24,'e2',24,'e3',18);
if numel(cases)~=expectedCaseCounts.(key) || ...
        sum(counts)~=expectedRunCounts.(key) || ...
        numel(unique(string({cases.id})))~=numel(cases)
    error('CODE3:ExampleRegistry', ...
        '%s must contain %d cases and %d recorded runs.',upper(key), ...
        expectedCaseCounts.(key),expectedRunCounts.(key));
end
if strcmp(key,'e3') && any(~strcmp({cases.medium_case},'Q4'))
    error('CODE3:E3MediumLeak', ...
        'E3 contains only the main Q4 medium; Q2/Q4/Q8 belongs to Q.');
end
end
