function finish_run(run_directory)
%FINISH_RUN Validate completed run records and export their tables and figures.

arguments
    run_directory (1,:) char
end

root = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'src')));
if ~isfolder(run_directory)
    run_directory = fullfile(root,run_directory);
end
data_file = fullfile(run_directory,'results.mat');
if ~isfile(data_file)
    error('finish_run:MissingResults','Result file not found: %s',data_file);
end
loaded = load(data_file);
cfg = loaded.cfg;
if isfield(cfg,'parameter_study')
    error('CODE3:CalibrationFinishUnsupported', ...
        'Parameter studies export their results through run_parameter_study. Rerun the original study if its export did not finish.');
end
if isfield(loaded,'results')
    records=loaded.results; kind='theory';
elseif isfield(loaded,'runs')
    records=loaded.runs; kind='comparison';
else
    error('finish_run:InvalidResults','results.mat contains neither results nor runs.');
end
if isempty(records) || ~all([records.completed])
    error('finish_run:Incomplete','At least one case is incomplete; this run cannot be marked as completed.');
end
cfg.output_dir = run_directory;
summary=table();
if strcmp(kind,'theory')
    write_results(records,cfg);
else
    summary=write_comparison_results(records,cfg);
end
collection=kind;
if isfield(cfg,'run_plan') && ~isempty(cfg.run_plan)
    collection=char(cfg.run_plan(1).suite);
end
write_manifest(cfg,collection,'completed','');
finalize_experiment_outputs(cfg.output_dir,collection,cfg,records,summary);
fprintf('Verified %d run records. Result directory: %s\n',numel(records),run_directory);
end
