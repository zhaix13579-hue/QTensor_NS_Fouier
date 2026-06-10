function packed = BE2_pack_closure_pointwise_blocks_periodic(closure, opts)
%BE2_PACK_CLOSURE_POINTWISE_BLOCKS_PERIODIC Normalize closure block aliases.
%   M4tensor_Q returns local M, M_inv, m4P, and Q4 blocks. The periodic code
%   historically stores m4P as N and the fourth output as M4 in some paths.
%   This helper exposes the uniform Round 53 names and records availability.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    if ~isstruct(closure)
        error('BE2_pack_closure_pointwise_blocks_periodic:InvalidClosure', ...
            'closure must be a struct.');
    end

    [M, M_meta] = pick_block(closure, {'M'}, "M", opts);
    [M_inv, M_inv_meta] = pick_block(closure, {'M_inv'}, "M_inv", opts);
    [m4P, m4P_meta] = pick_block(closure, {'m4P', 'N'}, "m4P", opts);
    [Q4, Q4_meta] = pick_Q4(closure, opts);

    packed = struct();
    packed.M = M;
    packed.M_inv = M_inv;
    packed.m4P = m4P;
    packed.Q4 = Q4;
    packed.M_available = M_meta.available;
    packed.M_inv_available = M_inv_meta.available;
    packed.m4P_available = m4P_meta.available;
    packed.Q4_available = Q4_meta.available;
    packed.objects = [M_meta; M_inv_meta; m4P_meta; Q4_meta];
    packed.available_names = string({packed.objects([packed.objects.available]).name});
    packed.unavailable_names = string({packed.objects(~[packed.objects.available]).name});
    packed.uses_global_sparse_production = false;
    packed.uses_finite_difference_jvp = false;
    packed.production_validated = false;
    packed.pressure_diagnostic_only = true;
end

function [block, meta] = pick_block(closure, candidates, object_name, opts)
    block = [];
    source = "";
    for k = 1:numel(candidates)
        name = candidates{k};
        if isfield(closure, name)
            value = closure.(name);
            if usable_block(value)
                block = normalize_block_layout(value, opts);
                source = "closure." + string(name);
                break;
            end
        end
    end
    meta = make_meta(object_name, block, source);
end

function [block, meta] = pick_Q4(closure, opts)
    block = [];
    source = "";
    if isfield(closure, 'Q4') && usable_block(closure.Q4)
        block = normalize_block_layout(closure.Q4, opts);
        source = "closure.Q4";
    elseif isfield(closure, 'M4') && usable_block(closure.M4)
        block = normalize_block_layout(closure.M4, opts);
        source = "closure.M4_alias_from_M4tensor_Q_fourth_output";
    end
    meta = make_meta("Q4", block, source);
end

function tf = usable_block(value)
    tf = isnumeric(value) && (ismatrix(value) || ndims(value) == 4) && ...
        any(isfinite(value(:)));
end

function block = normalize_block_layout(value, opts)
    if ismatrix(value)
        block = reshape(value, 1, 1, size(value, 1), size(value, 2));
        return;
    end
    layout = string(get_value(opts, 'closure_block_layout', ...
        get_value(opts, 'pointwise_block_layout', "auto")));
    if layout == "grid_first"
        block = value;
    elseif layout == "component_first"
        block = permute(value, [4, 3, 1, 2]);
    elseif size(value, 1) == 5 && size(value, 2) == 5 && ...
            ~(size(value, 3) == 5 && size(value, 4) == 5)
        block = permute(value, [4, 3, 1, 2]);
    else
        block = value;
    end
    if ndims(block) ~= 4
        error('BE2_pack_closure_pointwise_blocks_periodic:InvalidBlock', ...
            'normalized block must be 4-D.');
    end
end

function meta = make_meta(object_name, block, source)
    meta = struct();
    meta.name = string(object_name);
    meta.available = ~isempty(block);
    meta.source = source;
    if meta.available
        meta.layout = "grid_first";
        meta.Ny = size(block, 1);
        meta.Nx = size(block, 2);
        meta.local_dim_out = size(block, 3);
        meta.local_dim_in = size(block, 4);
        meta.all_finite = all(isfinite(block(:)));
    else
        meta.layout = "";
        meta.Ny = NaN;
        meta.Nx = NaN;
        meta.local_dim_out = NaN;
        meta.local_dim_in = NaN;
        meta.all_finite = false;
    end
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
