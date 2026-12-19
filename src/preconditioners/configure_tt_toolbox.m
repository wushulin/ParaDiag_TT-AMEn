function cfg = configure_tt_toolbox(cfg)
%CONFIGURE_TT_TOOLBOX Locates the bundled or user-configured TT-Toolbox.
% Add the toolbox implementation directories to the MATLAB path.

root = strtrim(cfg.tt_toolbox_root);
if isempty(root)
    root = strtrim(getenv('TT_TOOLBOX_ROOT'));
end
if isempty(root) && isfield(cfg, 'root')
    bundled_root = fullfile(cfg.root, 'external', 'TT-Toolbox-master');
    if isfolder(bundled_root)
        root = bundled_root;
    end
end
cfg.tt_available = false;
cfg.tt_toolbox_version = "unknown";
if isempty(root)
    % Use the TT-Toolbox installation on the MATLAB path.
    has_tt_tensor = exist('tt_tensor', 'class') == 8 || ...
        exist('tt_tensor', 'file') == 2;
    amen_file = which('amen_solve2');
    if ~isempty(amen_file) && has_tt_tensor
        cfg.tt_toolbox_root = fileparts(fileparts(amen_file));
        cfg.tt_available = true;
        cfg.tt_toolbox_version = "path_provided_unknown_version";
    end
    return;
end
if ~isfolder(root)
    error('TTAMEN:MissingToolbox', 'TT_TOOLBOX_ROOT is not a directory: %s', root);
end
% Add implementation directories and exclude documentation directories.
addpath(root);
subdirs = {'core','exp','cross','fmex','misc','solve'};
for k = 1:numel(subdirs)
    folder = fullfile(root, subdirs{k});
    if isfolder(folder)
        addpath(folder);
    end
end
has_tt_tensor = exist('tt_tensor', 'class') == 8 || ...
    exist('tt_tensor', 'file') == 2;
if exist('amen_solve2', 'file') ~= 2 || ~has_tt_tensor
    error('TTAMEN:InvalidToolbox', ...
        'The configured directory does not expose amen_solve2 and tt_tensor.');
end
cfg.tt_toolbox_root = root;
cfg.tt_available = true;
cfg.tt_toolbox_version = "2.2.2";
end
