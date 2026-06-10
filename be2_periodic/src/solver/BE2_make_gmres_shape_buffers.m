function buffers = BE2_make_gmres_shape_buffers(ops, opts)
%BE2_MAKE_GMRES_SHAPE_BUFFERS Allocate default-off GMRES shape buffers.
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    if ~isstruct(ops) || ~isfield(ops, 'Nx') || ~isfield(ops, 'Ny')
        error('BE2_make_gmres_shape_buffers:InvalidOps', ...
            'ops must contain Nx and Ny.');
    end
    buffers = struct();
    buffers.Nx = ops.Nx;
    buffers.Ny = ops.Ny;
    buffers.q = zeros(ops.Ny, ops.Nx, 5);
    buffers.v = zeros(ops.Ny, ops.Nx, 3);
    buffers.dQ = zeros(ops.Ny, ops.Nx, 5);
    buffers.dV = zeros(ops.Ny, ops.Nx, 3);
    buffers.fft_temp_q = zeros(ops.Ny, ops.Nx, 5);
    buffers.fft_temp_v = zeros(ops.Ny, ops.Nx, 3);
    buffers.unknown = zeros(8 * ops.Nx * ops.Ny, 1);
    buffers.cached_jvp_output = [];
    buffers.cached_krylov_vectors = [];
    buffers.cached_preconditioned_vectors = [];
    buffers.is_default_off = true;
    buffers.pressure_diagnostic_only = true;
    buffers.production_validated = false;
end
