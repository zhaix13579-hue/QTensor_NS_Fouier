function [Bv, Bx, By] = BE_block5_fields(B, ops)
    % Extract pointwise scalar fields from a 5-by-5 block diagonal operator.
    %
    % Optimized version: for block5 inputs, cache B_{ij} and its Legendre
    % derivatives by B.id.  m4P and Q4 are frozen in a time step, so the same
    % 25 derivative fields are reused across residual/Jacobian calls.

    n = ops.n;
    N = n * n;
    want_derivatives = (nargout > 1);

    persistent cache_keys cache_Bv cache_Bx cache_By cache_has_deriv
    if isempty(cache_keys)
        cache_keys = {};
        cache_Bv = {};
        cache_Bx = {};
        cache_By = {};
        cache_has_deriv = [];
    end

    use_cache = isstruct(B) && isfield(B, 'format') && strcmp(B.format, 'block5');
    if use_cache
        if ~isfield(ops, 'Length')
            error('BE_block5_fields:MissingLength', ...
                'Block5 cache requires ops.Length. Build ops with BE_legendre_operators(n, Length).');
        end
        if B.n ~= n || B.N ~= N
            error('BE_block5_fields:SizeMismatch', ...
                'The block operator size does not match ops.n.');
        end
        key = sprintf('%d_%d_%.17g', B.id, n, ops.Length);
        hit = find(strcmp(cache_keys, key), 1);
        if ~isempty(hit) && (~want_derivatives || cache_has_deriv(hit))
            Bv = cache_Bv{hit};
            if want_derivatives
                Bx = cache_Bx{hit};
                By = cache_By{hit};
            end
            return;
        end
        blocks = B.blocks;
    else
        key = '';
        if ~isequal(size(B), [5 * N, 5 * N])
            error('BE_block5_fields:InvalidSize', ...
                'B must be a 5*n*n by 5*n*n block diagonal matrix.');
        end
        blocks = zeros(5, 5, N);
        for row = 1:5
            rows = row:5:5 * N;
            for col = 1:5
                cols = col:5:5 * N;
                ind = sub2ind(size(B), rows, cols);
                blocks(row, col, :) = reshape(full(B(ind)), 1, 1, N);
            end
        end
    end

    Bv = cell(5, 5);
    if ~want_derivatives
        for row = 1:5
            for col = 1:5
                Bv{row, col} = reshape(blocks(row, col, :), [], 1);
            end
        end
        if use_cache
            [cache_keys, cache_Bv, cache_Bx, cache_By, cache_has_deriv] = ...
                update_cache(cache_keys, cache_Bv, cache_Bx, cache_By, cache_has_deriv, key, Bv, [], [], false);
        end
        return;
    end

    B_fields = zeros(n, n, 25);
    page = 0;
    for row = 1:5
        for col = 1:5
            page = page + 1;
            values = reshape(blocks(row, col, :), [], 1);
            Bv{row, col} = values;
            B_fields(:, :, page) = reshape(values, n, n);
        end
    end

    [Fx, Fy] = BE_legendre_derivatives(B_fields, ops);
    Bx = cell(5, 5);
    By = cell(5, 5);
    page = 0;
    for row = 1:5
        for col = 1:5
            page = page + 1;
            Bx{row, col} = reshape(Fx(:, :, page), [], 1);
            By{row, col} = reshape(Fy(:, :, page), [], 1);
        end
    end

    if use_cache
        [cache_keys, cache_Bv, cache_Bx, cache_By, cache_has_deriv] = ...
            update_cache(cache_keys, cache_Bv, cache_Bx, cache_By, cache_has_deriv, key, Bv, Bx, By, true);
    end
end

function [keys, Bv_cache, Bx_cache, By_cache, has_deriv] = update_cache(keys, Bv_cache, Bx_cache, By_cache, has_deriv, key, Bv, Bx, By, deriv_flag)
    max_entries = 4;
    hit = find(strcmp(keys, key), 1);
    if isempty(hit)
        keys{end+1} = key;
        Bv_cache{end+1} = Bv;
        Bx_cache{end+1} = Bx;
        By_cache{end+1} = By;
        has_deriv(end+1) = deriv_flag;
        if numel(keys) > max_entries
            keys = keys(2:end);
            Bv_cache = Bv_cache(2:end);
            Bx_cache = Bx_cache(2:end);
            By_cache = By_cache(2:end);
            has_deriv = has_deriv(2:end);
        end
    else
        Bv_cache{hit} = Bv;
        Bx_cache{hit} = Bx;
        By_cache{hit} = By;
        has_deriv(hit) = deriv_flag;
    end
end
