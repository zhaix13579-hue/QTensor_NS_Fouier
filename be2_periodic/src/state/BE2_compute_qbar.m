function [qbar, info] = BE2_compute_qbar(q_cur, q_prev, opts)
%BE2_COMPUTE_QBAR Second-order extrapolated q-field.
%   qbar = 1.5*q_cur - 0.5*q_prev.
%
%   q_cur and q_prev must have identical shape.  For periodic q-fields this
%   shape is Ny-by-Nx-by-5.  This utility intentionally does not project qbar;
%   Q_epsilon projection is applied only inside closure/mobility assembly.
    if nargin < 3
        opts = struct(); %#ok<NASGU>
    end
    if ~isequal(size(q_cur), size(q_prev))
        error('BE2_compute_qbar:SizeMismatch', 'q_cur and q_prev must have identical size.');
    end

    qbar = 1.5 .* q_cur - 0.5 .* q_prev;

    info = struct();
    info.qbar_norm = norm(qbar(:), 2);
    info.qcur_norm = norm(q_cur(:), 2);
    info.qprev_norm = norm(q_prev(:), 2);
    info.qbar_minus_qcur_norm = norm(qbar(:) - q_cur(:), 2);
end
