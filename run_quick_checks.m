function data = run_quick_checks()
%RUN_QUICK_CHECKS Run the deterministic algebraic tests.

root = fileparts(mfilename('fullpath'));
cd(root);
data = run_tests();
end
