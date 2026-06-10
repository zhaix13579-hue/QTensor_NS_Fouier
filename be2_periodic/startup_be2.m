function startup_be2()
%STARTUP_BE2 Add BE2 periodic prototype paths.
    root = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(root, 'src')));
    addpath(genpath(fullfile(root, 'tests')));
    addpath(genpath(fullfile(root, 'examples')));

    old_matlab = fullfile(root, '..', 'matlab');
    if exist(old_matlab, 'dir')
        addpath(genpath(old_matlab));
    end
end
