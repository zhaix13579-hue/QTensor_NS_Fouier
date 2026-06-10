function U0 = BE2_initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, params, opts)
%BE2_INITIAL_GUESS_SECOND_ORDER Experimental initial guess for smoke solvers.
%   Default is the conservative guess q_guess=q_cur, v_guess=v_cur.  If
%   opts.initial_guess_theta is nonzero, a linear extrapolation is attempted
%   and q is backtracked toward q_cur if needed for physical admissibility.
    if nargin < 6 || isempty(params)
        params = struct(); %#ok<NASGU>
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_inputs(q_cur, q_prev, v_cur, v_prev, ops);

    theta = opts.initial_guess_theta;
    q_proposed = q_cur + theta .* (q_cur - q_prev);
    v_guess = v_cur + theta .* (v_cur - v_prev);

    [q_guess, ~, ls_info] = BE2_line_search_admissible_qfield(q_cur, q_proposed, opts);
    if ~ls_info.success
        error('BE2_initial_guess_second_order:InadmissibleInitialGuess', ...
            'could not find an admissible q initial guess.');
    end

    U0 = BE2_pack_unknown_qv(q_guess, v_guess);
end

function validate_inputs(q_cur, q_prev, v_cur, v_prev, ops)
    if ndims(q_cur) ~= 3 || ~isequal(size(q_cur), [ops.Ny, ops.Nx, 5])
        error('BE2_initial_guess_second_order:InvalidQCur', 'q_cur must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_prev), size(q_cur))
        error('BE2_initial_guess_second_order:InvalidQPrev', 'q_prev must match q_cur.');
    end
    if ndims(v_cur) ~= 3 || ~isequal(size(v_cur), [ops.Ny, ops.Nx, 3])
        error('BE2_initial_guess_second_order:InvalidVCur', 'v_cur must be Ny-by-Nx-by-3.');
    end
    if ~isequal(size(v_prev), size(v_cur))
        error('BE2_initial_guess_second_order:InvalidVPrev', 'v_prev must match v_cur.');
    end
end
