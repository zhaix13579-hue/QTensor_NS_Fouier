function blocks = BE2_build_pointwise_tensor_blocks_expanded_periodic( ...
        U_base, step_cache, ops, params, opts)
%BE2_BUILD_POINTWISE_TENSOR_BLOCKS_EXPANDED_PERIODIC Build local JVP blocks.
%   This keeps only terms that can be stored as local blocks from dU to the
%   residual. Round 52 handles M*DIplus as a two-stage operation: first build
%   the analytic DIplus(dq) vector, then apply the left M blocks pointwise.
    if nargin < 5 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_inputs(U_base, ops);

    blocks = BE2_build_pointwise_tensor_blocks_periodic(U_base, ...
        step_cache, ops, params, opts);
    blocks.kind = "round51_expanded_pointwise_tensor_blocks";
    blocks.has_local_M_DIplus = false;
    blocks.has_round52_M_DIplus_pointwise_apply_policy = true;
    blocks.q_cur_source = "unavailable";
    blocks.uses_finite_difference_jvp = false;
    blocks.uses_global_sparse = false;
    blocks.excludes_fft_derivative_terms = true;
    blocks.newton_local_dependency = true;
    blocks.invalidates_on_newton_base_change = true;
    blocks.invalidates_on_step_cache_change = true;

    if get_value(opts, 'allow_round51_M_DIplus_pointwise', false)
        blocks.round51_M_DIplus_local_basis_disabled_by_round52 = true;
    end
    blocks.terms_left_in_original_path = unique([ ...
        string(blocks.terms_left_in_original_path(:)); ...
        "DIplus vector generation remains matrix-free; Round 52 applies M pointwise after DIplus is available"], ...
        'stable');
end

function validate_inputs(U_base, ops)
    if ~isvector(U_base) || numel(U_base) ~= 8 * ops.Nx * ops.Ny
        error('BE2_build_pointwise_tensor_blocks_expanded_periodic:InvalidUBase', ...
            'U_base must have length 8*Nx*Ny.');
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
