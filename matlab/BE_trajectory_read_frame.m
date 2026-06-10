function [qv, t, meta, p, diag] = BE_trajectory_read_frame(filename_or_dir, step)
%BE_TRAJECTORY_READ_FRAME  Read one saved frame.
%
% This function supports both storage formats:
%   1) old single MAT-file format with qv_history(:, step+1), and
%   2) new one-file-per-step directory format with step_000000.mat files.
%
% Examples:
%   [qv, t] = BE_trajectory_read_frame('trajectory_dirichlet_legendre.mat', 100);
%   [qv, t, meta, p] = BE_trajectory_read_frame('trajectory_dirichlet_legendre_steps', 'latest');

    if nargin < 2 || isempty(step)
        step = 'latest';
    end

    if exist(filename_or_dir, 'dir') == 7
        [qv, p, t, ~, meta, diag] = BE_stepfile_read_frame(filename_or_dir, step);
        return;
    end

    if ischar(step) || isstring(step)
        if strcmp(char(step), 'latest')
            mtmp = matfile(filename_or_dir);
            step = double(mtmp.completed_step);
        else
            step = str2double(char(step));
        end
    end

    m = matfile(filename_or_dir);
    qv = double(m.qv_history(:, step + 1));
    t = m.t(1, step + 1);
    p = [];
    diag = struct();
    try
        meta = m.meta;
    catch
        meta = struct();
    end
end
