function blocks = BE2_build_pointwise_tensor_blocks_periodic(U_base, step_cache, ops, params, opts)
%BE2_BUILD_POINTWISE_TENSOR_BLOCKS_PERIODIC Build safe local JVP blocks.
%   Round 49 only moves the trivially local mass/rho blocks. FFT derivative
%   and mixed derivative terms remain in the original analytic path.
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    params = BE2_default_params(params);
    validate_inputs(U_base, ops);
    Ny = ops.Ny;
    Nx = ops.Nx;
    blocks = struct();
    blocks.Aqq = zeros(Ny, Nx, 5, 5);
    blocks.Aqv = zeros(Ny, Nx, 5, 3);
    blocks.Avq = zeros(Ny, Nx, 3, 5);
    blocks.Avv = zeros(Ny, Nx, 3, 3);
    eye5 = eye(5);
    eye3 = params.rho_s .* eye(3);
    for row = 1:5
        for col = 1:5
            blocks.Aqq(:, :, row, col) = eye5(row, col);
        end
    end
    for row = 1:3
        for col = 1:3
            blocks.Avv(:, :, row, col) = eye3(row, col);
        end
    end
    blocks.Nx = Nx;
    blocks.Ny = Ny;
    blocks.split_completeness = "partial";
    blocks.terms_moved_to_pointwise_blocks = ["Q residual dq_new mass", ...
        "momentum residual rho_s dv_tilde_new mass"];
    blocks.terms_left_in_original_path = ["Iplus and DIplus", ...
        "advection derivatives", "div_N_mu", "div_kappaM4", ...
        "gradQ_dot_mu", "viscous spectral derivatives", ...
        "pressure/projection FFT terms"];
    blocks.excludes_fft_derivative_terms = true;
    blocks.uses_global_sparse = false;
    if isstruct(step_cache) && isfield(step_cache, 'dependency_hash')
        blocks.step_cache_dependency_hash = step_cache.dependency_hash;
    else
        blocks.step_cache_dependency_hash = "";
    end
end

function validate_inputs(U_base, ops)
    if ~isvector(U_base) || numel(U_base) ~= 8 * ops.Nx * ops.Ny
        error('BE2_build_pointwise_tensor_blocks_periodic:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
end
