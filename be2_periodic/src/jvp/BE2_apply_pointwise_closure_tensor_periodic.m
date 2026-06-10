function y = BE2_apply_pointwise_closure_tensor_periodic(T, x, opts)
%BE2_APPLY_POINTWISE_CLOSURE_TENSOR_PERIODIC Apply local closure tensors.
%   The current M4tensor_Q closure objects m4P and Q4 are stored as local
%   coordinate matrices, so this wrapper uses the same pointwise operator
%   contraction as the block helper while keeping a tensor-specific API.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    y = BE2_apply_pointwise_closure_block_periodic(T, x, opts);
end
