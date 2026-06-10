function [R_forced, terms] = BE2_residual_coupled_forced_experiment( ...
    U_vec, q_cur, q_prev, v_cur, v_prev, p_cur, forcing, ops, params, opts)
%BE2_RESIDUAL_COUPLED_FORCED_EXPERIMENT Experiment-only forced residual.
%   R_forced(U) = R_unforced(U) - forcing.R.  The forcing is independent of
%   U, so the analytic JVP remains the original unforced JVP.
    if nargin < 9 || isempty(params)
        params = struct();
    end
    if nargin < 10 || isempty(opts)
        opts = struct();
    end
    params = BE2_default_params(params);
    opts = BE2_default_options(opts);
    validate_forcing(forcing, U_vec);

    [R_unforced, unforced_terms] = BE2_residual_coupled_second_order_periodic( ...
        U_vec, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, opts);
    R_forced = R_unforced(:) - forcing.R(:);

    if nargout > 1
        terms = struct();
        terms.unforced = unforced_terms;
        terms.forcing_norm = norm(forcing.R(:), 2);
        terms.unforced_norm = norm(R_unforced(:), 2);
        terms.forced_norm = norm(R_forced(:), 2);
        terms.experiment_only = true;
    end
end

function validate_forcing(forcing, U_vec)
    if ~isstruct(forcing) || ~isfield(forcing, 'R')
        error('BE2_residual_coupled_forced_experiment:InvalidForcing', ...
            'forcing must contain field R.');
    end
    if numel(forcing.R) ~= numel(U_vec)
        error('BE2_residual_coupled_forced_experiment:ForcingSizeMismatch', ...
            'forcing.R must match U_vec length.');
    end
end

