function [qv, p, t, step, meta, diag] = BE_stepfile_read_frame(outdir, step_request)
%BE_STEPFILE_READ_FRAME  Read one frame saved by BE_stepfile_writer_append.
%
% Examples:
%   [qv, p, t, step] = BE_stepfile_read_frame('trajectory_dirichlet_legendre_steps', 'latest');
%   [qv, p, t, step] = BE_stepfile_read_frame('trajectory_dirichlet_legendre_steps', 200);

    if nargin < 2 || isempty(step_request)
        step_request = 'latest';
    end

    if ischar(step_request) || isstring(step_request)
        if strcmp(char(step_request), 'latest')
            step = BE_stepfile_find_latest(outdir);
            latest_info = fullfile(outdir, 'latest_step.mat');
            if exist(latest_info, 'file') == 2
                s = load(latest_info);
                if isfield(s, 'qv') && isfield(s, 'p')
                    qv = double(s.qv(:));
                    p = double(s.p(:));
                    t = double(s.latest_time);
                    step = double(s.latest_step);
                    if isfield(s, 'diag')
                        diag = s.diag;
                    else
                        diag = struct();
                    end
                    meta = load_metadata(outdir);
                    return;
                end

                if isfield(s, 'latest_file') && exist(s.latest_file, 'file') == 2
                    full_step_file = s.latest_file;
                    full_step = load(full_step_file, 'qv', 'p', 't', 'step', 'diag');
                    qv = double(full_step.qv(:));
                    p = double(full_step.p(:));
                    t = double(full_step.t);
                    step = double(full_step.step);
                    if isfield(full_step, 'diag')
                        diag = full_step.diag;
                    else
                        diag = struct();
                    end
                    meta = load_metadata(outdir);
                    return;
                end

                if isfield(s, 'latest_step')
                    full_step_file = find_latest_full_step_file(outdir, double(s.latest_step));
                    full_step = load(full_step_file, 'qv', 'p', 't', 'step', 'diag');
                    qv = double(full_step.qv(:));
                    p = double(full_step.p(:));
                    t = double(full_step.t);
                    step = double(full_step.step);
                    if isfield(full_step, 'diag')
                        diag = full_step.diag;
                    else
                        diag = struct();
                    end
                    meta = load_metadata(outdir);
                    return;
                end
            end
        else
            step = str2double(char(step_request));
            if isnan(step)
                error('Unknown step_request: %s', char(step_request));
            end
        end
    else
        step = double(step_request);
    end

    filename = BE_stepfile_name(outdir, step);
    if exist(filename, 'file') ~= 2
        error('Step file does not exist: %s', filename);
    end

    s = load(filename, 'qv', 'p', 't', 'step', 'diag');
    qv = double(s.qv(:));
    p = double(s.p(:));
    t = double(s.t);
    step = double(s.step);
    if isfield(s, 'diag')
        diag = s.diag;
    else
        diag = struct();
    end

    meta = load_metadata(outdir);
end

function meta = load_metadata(outdir)
    meta_file = fullfile(outdir, 'metadata.mat');
    if exist(meta_file, 'file') == 2
        sm = load(meta_file, 'metadata');
        meta = sm.metadata;
    else
        meta = struct();
    end
end

function filename = find_latest_full_step_file(outdir, latest_step)
    latest_step = floor(double(latest_step));
    for k = latest_step:-1:0
        candidate = BE_stepfile_name(outdir, k);
        if exist(candidate, 'file') == 2
            filename = candidate;
            return;
        end
    end
    error('BE_stepfile_read_frame:NoFullStepFile', ...
        'No full step file exists in %s at or before step %d.', outdir, latest_step);
end
