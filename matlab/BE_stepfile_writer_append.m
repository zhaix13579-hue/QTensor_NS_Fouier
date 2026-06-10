function writer = BE_stepfile_writer_append(writer, step, t, qv, p, diag, write_full_frame)
%BE_STEPFILE_WRITER_APPEND  Save one completed time step to one MAT file.
%
% The write is done through a temporary file and then renamed, so an
% interrupted write is less likely to corrupt an already completed step.

    if isempty(writer)
        return;
    end
    if nargin < 6 || isempty(diag)
        diag = struct();
    end
    if nargin < 7 || isempty(write_full_frame)
        write_full_frame = true;
    end
    if numel(qv) ~= writer.state_size
        error('State size mismatch: got %d entries, expected %d.', numel(qv), writer.state_size);
    end
    if numel(p) ~= writer.pressure_size
        error('Pressure size mismatch: got %d entries, expected %d.', numel(p), writer.pressure_size);
    end

    step = double(step);
    t = double(t);

    if strcmp(writer.precision, 'single')
        qv = single(qv(:)); %#ok<NASGU>
        p = single(p(:));   %#ok<NASGU>
    else
        qv = double(qv(:)); %#ok<NASGU>
        p = double(p(:));   %#ok<NASGU>
    end

    filename = BE_stepfile_name(writer.outdir, step);
    if write_full_frame
        tmpname = [filename, '.tmp'];
        if exist(tmpname, 'file') == 2
            delete(tmpname);
        end

        save(tmpname, 'step', 't', 'qv', 'p', 'diag', '-v7.3');
        movefile(tmpname, filename, 'f');
    end

    latest_step = uint32(step); %#ok<NASGU>
    latest_time = t; %#ok<NASGU>
    latest_file = filename; %#ok<NASGU>
    latest_has_full_step_file = logical(write_full_frame); %#ok<NASGU>
    latest_tmp = fullfile(writer.outdir, 'latest_step.mat.tmp');
    latest_name = fullfile(writer.outdir, 'latest_step.mat');
    if exist(latest_tmp, 'file') == 2
        delete(latest_tmp);
    end
    latest_save_mode = 'state_only';
    if isfield(writer, 'latest_save_mode') && ~isempty(writer.latest_save_mode)
        latest_save_mode = lower(char(writer.latest_save_mode));
    end

    switch latest_save_mode
        case 'pointer_only'
            save(latest_tmp, 'latest_step', 'latest_time', 'latest_file', ...
                'latest_has_full_step_file', '-v7.3');
        case 'state_only'
            save(latest_tmp, 'latest_step', 'latest_time', 'latest_file', ...
                'latest_has_full_step_file', 'qv', 'p', '-v7.3');
        case 'full'
            save(latest_tmp, 'latest_step', 'latest_time', 'latest_file', ...
                'latest_has_full_step_file', 'qv', 'p', 'diag', '-v7.3');
        otherwise
            error('BE_stepfile_writer_append:InvalidLatestSaveMode', ...
                'Unknown latest_save_mode: %s.', latest_save_mode);
    end
    movefile(latest_tmp, latest_name, 'f');

    writer.completed_step = uint32(step);
end
