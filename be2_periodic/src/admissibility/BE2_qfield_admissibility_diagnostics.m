function info = BE2_qfield_admissibility_diagnostics(q, opts)
%BE2_QFIELD_ADMISSIBILITY_DIAGNOSTICS Eigenvalue diagnostics for q-fields.
%   q is Ny-by-Nx-by-5.  This checks the physical Q range for q_new:
%       lambda_i > -1/3 and lambda_i < 2/3,
%   with a configurable safety margin opts.admissibility_margin.  It does
%   not apply Q_epsilon projection.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ndims(q) ~= 3 || size(q, 3) ~= 5
        error('BE2_qfield_admissibility_diagnostics:InvalidQ', ...
            'q must be Ny-by-Nx-by-5.');
    end

    margin = opts.admissibility_margin;
    lower = -1/3;
    upper = 2/3;
    Q = BE2_q5_to_Qmat(q);

    min_lambda = inf;
    max_lambda = -inf;
    min_distance_to_lower = inf;
    min_distance_to_upper = inf;
    num_violations = 0;

    for j = 1:size(q, 1)
        for i = 1:size(q, 2)
            Qloc = squeeze(Q(j, i, :, :));
            lambdas = eig((Qloc + Qloc.') / 2);
            min_lambda = min(min_lambda, min(lambdas));
            max_lambda = max(max_lambda, max(lambdas));
            lower_dist = min(lambdas - lower);
            upper_dist = min(upper - lambdas);
            min_distance_to_lower = min(min_distance_to_lower, lower_dist);
            min_distance_to_upper = min(min_distance_to_upper, upper_dist);
            if lower_dist <= margin || upper_dist <= margin
                num_violations = num_violations + 1;
            end
        end
    end

    info = struct();
    info.ok = (num_violations == 0);
    info.min_lambda = min_lambda;
    info.max_lambda = max_lambda;
    info.min_distance_to_lower = min_distance_to_lower;
    info.min_distance_to_upper = min_distance_to_upper;
    info.num_violations = num_violations;
    info.margin = margin;
end
