function finalize_experiment_outputs(runDirectory,collection,cfg,runs,summary)
%FINALIZE_EXPERIMENT_OUTPUTS Export the table or figure for one experiment group.
collection=char(string(collection));
switch collection
    case {'revision_e1','revision_e2','revision_e3'}
        selection=upper(extractAfter(collection,'revision_'));
        build_comparison_outputs(runDirectory,'',true,selection);
        if nargin>=5 && isfield(cfg,'amen_figure_case_id')
            try
                figureDir=fullfile(runDirectory,'figures');
                figureFiles=plot_amen_sweeps(runs,summary,cfg.amen_figure_case_id, ...
                    selection,figureDir);
                root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
                paperDir=fullfile(root,'results','paper_figures');
                if ~isfolder(paperDir), mkdir(paperDir); end
                for k=1:numel(figureFiles)
                    name=figureFiles{k};
                    copyfile(fullfile(figureDir,name),fullfile(paperDir,name));
                end
                fprintf('%s paper figure files copied to: %s\n',selection,paperDir);
            catch ME
                warning('CODE3:AMEnFigureSkipped','%s AMEn figure: %s',selection,ME.message);
            end
        end
    case 'revision_q'
        build_medium_outputs(runDirectory);
    case 'revision_figure_6_1'
        build_figure_6_1_output(runDirectory);
end
end
