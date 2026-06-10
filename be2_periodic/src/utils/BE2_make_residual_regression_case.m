function case_data = BE2_make_residual_regression_case(case_name, opts)
%BE2_MAKE_RESIDUAL_REGRESSION_CASE Build fixed coupled residual fixture data.
%   This function can be used to regenerate the Round 07 fixtures, but the
%   regression tests load saved .mat files and do not recompute expected
%   residuals dynamically.
    if nargin < 1 || isempty(case_name)
        case_name = 'baseline_smooth';
    end
    if nargin < 2 || isempty(opts)
        opts = struct();
    end

    switch char(case_name)
        case 'baseline_smooth'
            Nx = 8;
            Ny = 8;
            seed = 7;
            params = BE2_default_params(struct('dt', 1.2e-3, 'rho_s', 1.3, ...
                'eta', 0.7, 'c', 0.9, 'zeta', 1.1, 'I22', 0.8, 'm0', 1.4, ...
                'c02', 2.0, 'c21', 0.2, 'c22', 0.1, 'c24', 0.05));
            residual_opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
                'closure_diagnostics', true, 'radau_nq', 3, ...
                'return_full_context_terms', true));
            stress_projection = false;
        case 'projection_stress'
            Nx = 4;
            Ny = 4;
            seed = 11;
            params = BE2_default_params(struct('dt', 1.0e-3, 'rho_s', 1.2, ...
                'eta', 0.8, 'c', 0.7, 'zeta', 1.1, 'I22', 0.9, 'm0', 1.3, ...
                'c02', 2.0, 'c21', 0.18, 'c22', 0.11, 'c24', 0.05));
            residual_opts = BE2_default_options(struct('epsilon_projection', 2e-2, ...
                'closure_diagnostics', true, 'radau_nq', 3, ...
                'return_full_context_terms', true));
            stress_projection = true;
        otherwise
            error('BE2_make_residual_regression_case:UnknownCase', ...
                'unknown residual regression case "%s".', char(case_name));
    end

    if isfield(opts, 'radau_nq') && ~isempty(opts.radau_nq)
        residual_opts.radau_nq = opts.radau_nq;
    end

    ops = BE2_periodic_operators(Nx, Ny, 2*pi, 2*pi);
    fields = BE2_make_deterministic_fields(ops, params, residual_opts, seed);
    if stress_projection
        fields.q_cur = stress_q(ops);
        fields.q_prev = stress_q(ops);
    end
    fields.U_new_vec = BE2_pack_unknown_qv(fields.q_new, fields.v_tilde_new);

    [R, terms] = BE2_residual_coupled_second_order_periodic( ...
        fields.U_new_vec, fields.q_cur, fields.q_prev, fields.v_cur, fields.v_prev, ...
        fields.p_cur, ops, params, residual_opts);
    [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);

    case_data = struct();
    case_data.version = 1;
    case_data.case_name = char(case_name);
    case_data.Nx = Nx;
    case_data.Ny = Ny;
    case_data.params = params;
    case_data.opts_relevant = relevant_options(residual_opts);
    case_data.q_prev = fields.q_prev;
    case_data.q_cur = fields.q_cur;
    case_data.v_prev = fields.v_prev;
    case_data.v_cur = fields.v_cur;
    case_data.p_cur = fields.p_cur;
    case_data.U_new_vec = fields.U_new_vec;
    case_data.expected_R = R;
    case_data.expected_RQ = RQ;
    case_data.expected_Rv = Rv;
    case_data.expected_R_norm = terms.R_norm;
    case_data.expected_RQ_norm = terms.RQ_norm;
    case_data.expected_Rv_norm = terms.Rv_norm;
    case_data.expected_projection_count = terms.projection_count;
    case_data.expected_max_projection_correction = terms.max_projection_correction;
    case_data.expected_radau_nq = terms.radau_nq;
end

function q = stress_q(ops)
    q = zeros(ops.Ny, ops.Nx, 5);
    q(:, :, 1) = 1.20 + 0.01 * sin(ops.X);
    q(:, :, 2) = 0.01 * cos(ops.Y);
end

function out = relevant_options(opts)
    names = {'epsilon_projection', 'closure_diagnostics', 'radau_nq', ...
        'return_full_context_terms', 'use_projected_qbar_everywhere', ...
        'debug_c24_zero'};
    out = struct();
    for k = 1:numel(names)
        if isfield(opts, names{k})
            out.(names{k}) = opts.(names{k});
        end
    end
end
