function writer = BE_stepfile_writer_open(outdir, qv0, p0, ntime, dt, meta, opts)
%BE_STEPFILE_WRITER_OPEN  Open a one-file-per-step trajectory writer.
%
% This writer is designed for crash-safe restart.  Each time step is saved as
%     outdir/step_000000.mat, outdir/step_000001.mat, ...
% and the newest completed step is recorded in
%     outdir/latest_step.mat
%
% The saved step files contain at least
%     step, t, qv, p, diag
% where qv is the full Q/velocity state and p is the pressure/correction
% state carried by the time stepping code.
%
% opts.precision : 'single' or 'double'. Default: 'double'.
% opts.overwrite : true/false. Default: true.  Use false when restarting.

    if nargin < 5 || isempty(meta)
        meta = struct();
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts, 'precision') || isempty(opts.precision)
        opts.precision = 'double';
    end
    if ~isfield(opts, 'overwrite') || isempty(opts.overwrite)
        opts.overwrite = true;
    end
    if ~isfield(opts, 'latest_save_mode') || isempty(opts.latest_save_mode)
        opts.latest_save_mode = 'state_only';
    end
    if ~strcmp(opts.precision, 'single') && ~strcmp(opts.precision, 'double')
        error('opts.precision must be either ''single'' or ''double''.');
    end
    opts.latest_save_mode = lower(char(opts.latest_save_mode));
    if ~any(strcmp(opts.latest_save_mode, {'pointer_only', 'state_only', 'full'}))
        error('opts.latest_save_mode must be pointer_only, state_only, or full.');
    end

    if exist(outdir, 'dir') == 7
        if opts.overwrite
            rmdir(outdir, 's');
            mkdir(outdir);
        end
    else
        mkdir(outdir);
    end

    writer = struct();
    writer.outdir = outdir;
    writer.precision = opts.precision;
    writer.state_size = numel(qv0);
    writer.pressure_size = numel(p0);
    writer.ntime_requested = ntime;
    writer.dt = dt;
    writer.meta = meta;
    writer.latest_save_mode = opts.latest_save_mode;
    writer.completed_step = uint32(0);

    metadata = struct();
    metadata.project = getfield_with_default(meta, 'project', 'dirichlet_legendre');
    metadata.user_meta = meta;
    metadata.ntime_requested = ntime;
    metadata.dt = dt;
    metadata.state_size = writer.state_size;
    metadata.pressure_size = writer.pressure_size;
    metadata.storage_precision = opts.precision;
    metadata.latest_save_mode = opts.latest_save_mode;
    metadata.created_at = datestr(now, 31);
    metadata.file_pattern = 'step_%06d.mat';
    metadata.restart_hint = ['Set restart_from_step_files = true and ', ...
        'restart_step = ''latest'' in Qtensor_flow2D_main_legendre.m.'];

    save(fullfile(outdir, 'metadata.mat'), 'metadata', '-v7.3');
end

function val = getfield_with_default(s, name, default_val)
    if isstruct(s) && isfield(s, name)
        val = s.(name);
    else
        val = default_val;
    end
end
