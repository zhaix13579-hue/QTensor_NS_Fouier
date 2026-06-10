function writer = BE_trajectory_writer_open(filename, qv0, ntime, dt, meta, opts)
%BE_TRAJECTORY_WRITER_OPEN  Open a buffered MAT-file trajectory writer.
%
% writer = BE_trajectory_writer_open(filename, qv0, ntime, dt, meta, opts)
%
% The writer stores every time step directly on disk using a -v7.3 MAT file.
% It avoids keeping qv_save{j} in memory.  Columns correspond to time steps:
%     qv_history(:, step+1) = qv at physical time step "step".
%
% opts.precision   : 'single' or 'double' for stored qv_history. Default: 'single'.
% opts.buffer_size : number of frames accumulated before disk flush. Default: 50.
%                   Use 1 for maximum crash safety, larger values for faster I/O.
% opts.overwrite   : true/false. Default: true.

    if nargin < 5 || isempty(meta)
        meta = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'precision') || isempty(opts.precision)
        opts.precision = 'single';
    end
    if ~isfield(opts, 'buffer_size') || isempty(opts.buffer_size)
        opts.buffer_size = 50;
    end
    if ~isfield(opts, 'overwrite') || isempty(opts.overwrite)
        opts.overwrite = true;
    end
    if ~strcmp(opts.precision, 'single') && ~strcmp(opts.precision, 'double')
        error('opts.precision must be either ''single'' or ''double''.');
    end

    if exist(filename, 'file') == 2
        if opts.overwrite
            delete(filename);
        else
            error('Trajectory file already exists: %s', filename);
        end
    end

    state_size = numel(qv0);
    nframes = ntime + 1;  % includes initial state at step 0

    m = matfile(filename, 'Writable', true);

    % Preallocate on disk by touching only the final element.  This avoids
    % constructing a huge dense array in memory.
    if strcmp(opts.precision, 'single')
        m.qv_history(state_size, nframes) = single(0);
        qv_buffer = zeros(state_size, opts.buffer_size, 'single');
    else
        m.qv_history(state_size, nframes) = 0;
        qv_buffer = zeros(state_size, opts.buffer_size);
    end
    m.t(1, nframes) = 0;

    % Small metadata are cheap to store directly.
    m.dt = dt;
    m.ntime_requested = ntime;
    m.state_size = state_size;
    m.completed_step = uint32(0);
    m.storage_precision = opts.precision;
    m.buffer_size = opts.buffer_size;
    m.meta = meta;

    writer = struct();
    writer.filename = filename;
    writer.mat = m;
    writer.precision = opts.precision;
    writer.buffer_size = opts.buffer_size;
    writer.state_size = state_size;
    writer.qv_buffer = qv_buffer;
    writer.t_buffer = zeros(1, opts.buffer_size);
    writer.step_buffer = zeros(1, opts.buffer_size);
    writer.count = 0;
end
