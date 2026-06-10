function [vbar, info] = BE2_compute_vbar(v_cur, v_prev, opts)
%BE2_COMPUTE_VBAR Second-order extrapolated v-field.
%   vbar = 1.5*v_cur - 0.5*v_prev.
%
%   v_cur and v_prev must have identical shape.  For periodic velocity
%   fields this shape is Ny-by-Nx-by-3.  This utility performs no projection
%   or correction.
    if nargin < 3
        opts = struct(); %#ok<NASGU>
    end
    if ~isequal(size(v_cur), size(v_prev))
        error('BE2_compute_vbar:SizeMismatch', 'v_cur and v_prev must have identical size.');
    end

    vbar = 1.5 .* v_cur - 0.5 .* v_prev;

    info = struct();
    info.vbar_norm = norm(vbar(:), 2);
    info.vcur_norm = norm(v_cur(:), 2);
    info.vprev_norm = norm(v_prev(:), 2);
    info.vbar_minus_vcur_norm = norm(vbar(:) - v_cur(:), 2);
end
