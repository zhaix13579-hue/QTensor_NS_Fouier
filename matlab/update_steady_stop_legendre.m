function [steady_counter, steady_now] = update_steady_stop_legendre(step, q_rel, e_rel, run_opts, steady_counter)
%UPDATE_STEADY_STOP_LEGENDRE  C++-style steady-state stopping rule.
    if ~run_opts.enable_steady_stop || step < run_opts.steady_min_steps
        steady_counter = 0;
        steady_now = false;
        return;
    end

    q_ok = q_rel <= run_opts.steady_q_rel_tol;
    if ~q_ok
        steady_counter = 0;
        steady_now = false;
        return;
    end

    if ~isfield(run_opts, 'steady_use_energy') || ~run_opts.steady_use_energy
        steady_counter = steady_counter + 1;
    elseif isfinite(e_rel)
        if e_rel <= run_opts.steady_energy_rel_tol
            steady_counter = steady_counter + 1;
        else
            steady_counter = 0;
        end
    else
        % 能量没有在本步采样时，不推进也不清零已有的稳态计数。
        steady_counter = steady_counter;
    end

    steady_now = steady_counter >= run_opts.steady_patience;
end
