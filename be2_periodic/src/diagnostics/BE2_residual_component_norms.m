function norms = BE2_residual_component_norms(R, terms, ops, params, opts)
%BE2_RESIDUAL_COMPONENT_NORMS Summarize coupled residual component norms.
%   This diagnostic is read-only.  It assumes terms came from
%   BE2_residual_coupled_second_order_periodic with Q and V sub-terms.
    if nargin < 4 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 5 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    validate_inputs(R, terms, ops);

    [RQ, Rv] = BE2_unpack_unknown_qv(R, ops);

    norms = struct();
    norms.R_norm = norm(R(:), 2);
    norms.RQ_norm = norm(RQ(:), 2);
    norms.Rv_norm = norm(Rv(:), 2);

    norms.Q_left_norm = norm(terms.Q.left(:), 2);
    norms.Q_right_norm = norm(terms.Q.right(:), 2);
    norms.V_left_norm = norm(terms.V.left(:), 2);
    norms.V_right_norm = norm(terms.V.right(:), 2);

    norms.Q_advection_norm = combined_norm(terms.Q.adv_new, terms.Q.adv_cur);
    norms.Q_Iplus_norm = norm(terms.Q.M_Iplus(:), 2);
    norms.Q_kappaN_norm = combined_norm(terms.Q.KN_new, terms.Q.KN_cur);

    norms.V_advection_norm = combined_norm(terms.V.adv_new, terms.V.adv_cur);
    norms.V_pressure_norm = norm(terms.V.gradp(:), 2);
    norms.V_viscous_norm = combined_norm(terms.V.visc_new, terms.V.visc_cur);
    norms.V_divNmu_norm = combined_norm(terms.V.divN_Iplus, terms.V.divN_mu_minus);
    norms.V_divKM4_norm = combined_norm(terms.V.divKM4_new, terms.V.divKM4_cur);
    norms.V_gradQmu_norm = combined_norm(terms.V.gradQ_Iplus, terms.V.gradQ_mu_minus);
end

function value = combined_norm(a, b)
    value = norm([a(:); b(:)], 2);
end

function validate_inputs(R, terms, ops)
    if ~isvector(R) || numel(R) ~= 8 * ops.Nx * ops.Ny
        error('BE2_residual_component_norms:InvalidResidual', ...
            'R must be a vector of length 8*Nx*Ny.');
    end
    if ~isstruct(terms) || ~isfield(terms, 'Q') || ~isfield(terms, 'V')
        error('BE2_residual_component_norms:InvalidTerms', ...
            'terms must contain Q and V fields.');
    end

    q_required = {'left', 'right', 'adv_new', 'adv_cur', 'M_Iplus', 'KN_new', 'KN_cur'};
    v_required = {'left', 'right', 'adv_new', 'adv_cur', 'gradp', 'visc_new', 'visc_cur', ...
        'divN_Iplus', 'divN_mu_minus', 'divKM4_new', 'divKM4_cur', ...
        'gradQ_Iplus', 'gradQ_mu_minus'};
    require_fields(terms.Q, q_required, 'terms.Q');
    require_fields(terms.V, v_required, 'terms.V');
end

function require_fields(s, names, label)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('BE2_residual_component_norms:MissingField', ...
                '%s.%s is required.', label, names{k});
        end
    end
end
