function [ok, info] = BE2_is_qfield_admissible(q, opts)
%BE2_IS_QFIELD_ADMISSIBLE Check physical admissibility of a q-field.
%   This is a solver line-search check for q_new and does not project q.
    if nargin < 2
        opts = struct();
    end
    info = BE2_qfield_admissibility_diagnostics(q, opts);
    ok = info.ok;
end
