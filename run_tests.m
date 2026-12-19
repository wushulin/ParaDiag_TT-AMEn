function data=run_tests()
%RUN_TESTS Run the deterministic algebraic tests.
root=fileparts(mfilename('fullpath'));
% Set the package directories on the MATLAB path.
addpath(genpath(fullfile(root,'src')));
addpath(fullfile(root,'config'));
addpath(fullfile(root,'tests'));
cfg=paper_settings('pilot');
cfg.root=root;
cfg=configure_tt_toolbox(cfg);
rng(cfg.random_seed,'twister');
% Fix the seed for deterministic algebraic test cases.
data=algebraic_tests(cfg);
fprintf('passed %d/%d\n',sum(data.passed),height(data));
if any(~data.passed)
    disp(data(~data.passed,:));
    error('CODE3:TestsFailed','%d algebraic test(s) failed.',nnz(~data.passed));
end
end
