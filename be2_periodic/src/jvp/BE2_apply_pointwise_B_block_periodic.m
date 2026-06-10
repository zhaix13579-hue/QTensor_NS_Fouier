function y = BE2_apply_pointwise_B_block_periodic(B, w, opts)
%BE2_APPLY_POINTWISE_B_BLOCK_PERIODIC Apply B_i*w_i at each grid point.
%   This is the same spatial block-diagonal action as the M helper, with a
%   separate name for closure/stress tensor audits.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    y = BE2_apply_pointwise_M_block_periodic(B, w, opts);
end
