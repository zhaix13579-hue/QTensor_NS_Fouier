function y = BE2_apply_pointwise_tensor_operator_periodic(T, w, opts)
%BE2_APPLY_POINTWISE_TENSOR_OPERATOR_PERIODIC Apply local tensor blocks.
%   T is Ny-by-Nx-by-Nout-by-Nin and w is Ny-by-Nx-by-Nin. The operation is
%   y(j,i,:) = squeeze(T(j,i,:,:)) * squeeze(w(j,i,:)).
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    validate_inputs(T, w);
    mode = string(get_value(opts, 'pointwise_apply_mode', "vectorized"));
    if mode == "loop"
        y = apply_loop(T, w);
    else
        y = apply_vectorized(T, w);
    end
end

function y = apply_vectorized(T, w)
    Ny = size(T, 1);
    Nx = size(T, 2);
    nout = size(T, 3);
    nin = size(T, 4);
    y = zeros(Ny, Nx, nout);
    for row = 1:nout
        acc = zeros(Ny, Nx);
        for col = 1:nin
            acc = acc + T(:, :, row, col) .* w(:, :, col);
        end
        y(:, :, row) = acc;
    end
end

function y = apply_loop(T, w)
    Ny = size(T, 1);
    Nx = size(T, 2);
    nout = size(T, 3);
    y = zeros(Ny, Nx, nout);
    for j = 1:Ny
        for i = 1:Nx
            Tloc = squeeze(T(j, i, :, :));
            wloc = squeeze(w(j, i, :));
            y(j, i, :) = reshape(Tloc * wloc, 1, 1, nout);
        end
    end
end

function validate_inputs(T, w)
    if ~isnumeric(T) || ndims(T) ~= 4
        error('BE2_apply_pointwise_tensor_operator_periodic:InvalidTensor', ...
            'T must be Ny-by-Nx-by-Nout-by-Nin.');
    end
    if ~isnumeric(w) || ndims(w) ~= 3
        error('BE2_apply_pointwise_tensor_operator_periodic:InvalidVector', ...
            'w must be Ny-by-Nx-by-Nin.');
    end
    if size(T, 1) ~= size(w, 1) || size(T, 2) ~= size(w, 2) || ...
            size(T, 4) ~= size(w, 3)
        error('BE2_apply_pointwise_tensor_operator_periodic:SizeMismatch', ...
            'T and w dimensions are inconsistent.');
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
