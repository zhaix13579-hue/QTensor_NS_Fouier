function margin = BE2_q_margin_diagnostics(q, opts)
%BE2_Q_MARGIN_DIAGNOSTICS Boundary-distance diagnostics for q-fields.
%   q is Ny-by-Nx-by-5.  The physical eigenvalue bounds are -1/3 and 2/3.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_q_margin_diagnostics:InvalidQ', 'q must be Ny-by-Nx-by-5.');
    end

    adm = BE2_qfield_admissibility_diagnostics(q, opts);
    lower = -1/3;
    upper = 2/3;
    warning_margin = opts.q_boundary_warning_margin;

    margin = struct();
    margin.min_lambda = adm.min_lambda;
    margin.max_lambda = adm.max_lambda;
    margin.lower_bound = lower;
    margin.upper_bound = upper;
    margin.min_distance_to_lower = adm.min_distance_to_lower;
    margin.min_distance_to_upper = adm.min_distance_to_upper;
    margin.num_violations = adm.num_violations;
    margin.is_admissible = adm.ok;
    margin.is_close_to_boundary = ...
        (adm.min_distance_to_lower < warning_margin) || ...
        (adm.min_distance_to_upper < warning_margin);
    margin.warning_margin = warning_margin;
end
