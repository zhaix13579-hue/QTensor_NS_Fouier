function startup_be2()
%STARTUP_BE2 Add BE2 periodic core paths.
    root = fileparts(mfilename('fullpath'));
    add_if_dir(fullfile(root, 'src'));
    add_if_dir(fullfile(root, 'examples'));
    add_if_dir(fullfile(root, 'tests'));
end

function add_if_dir(path_value)
    if exist(path_value, 'dir') == 7
        addpath(genpath(path_value));
    end
end
