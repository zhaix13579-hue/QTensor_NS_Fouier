function audit = BE2_closure_block_apply_equivalence_audit(opts)
%BE2_CLOSURE_BLOCK_APPLY_EQUIVALENCE_AUDIT Tiny sparse-vs-pointwise audit.
%   Sparse block diagonal matrices are built only inside this tiny-grid debug
%   audit. Production residual/JVP paths remain matrix-free.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_make_periodic_solver_options(opts);
    opts.Nx = get_value(opts, 'Nx', 4);
    opts.Ny = get_value(opts, 'Ny', opts.Nx);
    ops = BE2_periodic_operators(opts.Nx, opts.Ny, opts.Lx, opts.Ly);
    params = BE2_periodic_params_from_options(opts);
    state0 = BE2_make_periodic_initial_state(ops, params, opts);
    ctx = BE2_make_Q_residual_context_periodic(state0.q_cur, ...
        state0.q_prev, state0.v_cur, state0.v_prev, ops, params, opts);
    packed = BE2_pack_closure_pointwise_blocks_periodic(ctx.closure, opts);

    names = ["M", "M_inv", "m4P", "Q4"];
    rows = repmat(empty_row(), numel(names), 1);
    for k = 1:numel(names)
        name = names(k);
        meta = packed.objects(k);
        rows(k).object_name = name;
        rows(k).available = meta.available;
        rows(k).source = meta.source;
        if ~meta.available
            rows(k).recommendation = "unavailable_no_apply_attempted";
            continue;
        end
        block = packed.(char(name));
        x = deterministic_field(size(block, 1), size(block, 2), ...
            size(block, 4), k);
        if name == "m4P" || name == "Q4"
            y_pointwise = BE2_apply_pointwise_closure_tensor_periodic(block, x, opts);
            loop_opts = opts;
            loop_opts.pointwise_apply_mode = "loop";
            y_loop = BE2_apply_pointwise_closure_tensor_periodic(block, x, loop_opts);
        else
            y_pointwise = BE2_apply_pointwise_closure_block_periodic(block, x, opts);
            loop_opts = opts;
            loop_opts.pointwise_apply_mode = "loop";
            y_loop = BE2_apply_pointwise_closure_block_periodic(block, x, loop_opts);
        end
        y_sparse = explicit_sparse_apply(block, x);
        rows(k).abs_error = norm(y_pointwise(:) - y_sparse(:), 2);
        rows(k).rel_error = rows(k).abs_error ./ max(1, norm(y_sparse(:), 2));
        rows(k).loop_rel_error = norm(y_pointwise(:) - y_loop(:), 2) ./ ...
            max(1, norm(y_pointwise(:), 2));
        rows(k).local_dim_out = size(block, 3);
        rows(k).local_dim_in = size(block, 4);
        rows(k).recommendation = "pointwise_apply_matches_tiny_sparse_debug";
    end

    bad_shape_rejected = catches_bad_shape(packed);
    rels = [rows.rel_error];
    loop_rels = [rows.loop_rel_error];
    finite_rels = rels(isfinite(rels));
    finite_loop_rels = loop_rels(isfinite(loop_rels));
    audit = struct();
    audit.rows = rows;
    audit.max_rel_error = max_or_zero(finite_rels);
    audit.max_loop_rel_error = max_or_zero(finite_loop_rels);
    audit.available_names = packed.available_names;
    audit.unavailable_names = packed.unavailable_names;
    audit.Q4_available = packed.Q4_available;
    audit.Q4_source = packed.objects(4).source;
    audit.bad_shape_rejected = bad_shape_rejected;
    audit.uses_global_sparse_debug_only = true;
    audit.uses_global_sparse_production = false;
    audit.uses_finite_difference_jvp = false;
    audit.production_validated = false;
    audit.pressure_diagnostic_only = true;
    audit.success = audit.max_rel_error <= 1.0e-12 && ...
        audit.max_loop_rel_error <= 1.0e-14 && bad_shape_rejected && ...
        ~audit.uses_global_sparse_production && ~audit.uses_finite_difference_jvp;
end

function row = empty_row()
    row = struct('object_name', "", 'available', false, 'source', "", ...
        'local_dim_out', NaN, 'local_dim_in', NaN, 'abs_error', NaN, ...
        'rel_error', NaN, 'loop_rel_error', NaN, 'recommendation', "");
end

function x = deterministic_field(Ny, Nx, ncomp, seed)
    idx = reshape(1:(Ny * Nx * ncomp), Ny, Nx, ncomp);
    x = sin((0.11 + 0.01 * seed) .* idx) + ...
        0.25 .* cos((0.07 + 0.02 * seed) .* idx);
end

function y = explicit_sparse_apply(block, x)
    Ny = size(block, 1);
    Nx = size(block, 2);
    nout = size(block, 3);
    nin = size(block, 4);
    N = Nx * Ny;
    A = sparse(nout * N, nin * N);
    for p = 1:N
        [j, i] = ind2sub([Ny, Nx], p);
        rows = (nout * (p - 1) + 1):(nout * p);
        cols = (nin * (p - 1) + 1):(nin * p);
        A(rows, cols) = squeeze(block(j, i, :, :));
    end
    y = unpack_local_field(A * pack_local_field(x), Nx, Ny, nout);
end

function ok = catches_bad_shape(packed)
    ok = false;
    try
        block = packed.M;
        BE2_apply_pointwise_closure_block_periodic(block, ...
            zeros(size(block, 1), size(block, 2), size(block, 4) + 1));
    catch
        ok = true;
    end
end

function vec = pack_local_field(field)
    cols = reshape(field, [], size(field, 3));
    vec = reshape(cols.', [], 1);
end

function field = unpack_local_field(vec, Nx, Ny, ncomp)
    cols = reshape(vec(:), ncomp, []).';
    field = reshape(cols, Ny, Nx, ncomp);
end

function value = max_or_zero(x)
    if isempty(x)
        value = 0;
    else
        value = max(x);
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
