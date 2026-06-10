function summary = run_BE2_periodic_solver_smoke()
%RUN_BE2_PERIODIC_SOLVER_SMOKE Exercise all built-in smooth initial cases.
%   These cases are solver-interface smoke checks, not physical conclusions.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(fullfile(root, 'src')));

    cases = ["case_01_near_isotropic_smooth", ...
        "case_02_velocity_vortex_smooth", ...
        "case_03_mixed_qv_smooth"];
    summary = repmat(struct('case_name', "", 'success', false, ...
        'reason', "", 'completed', 0, 'min_q_margin', NaN), numel(cases), 1);

    for k = 1:numel(cases)
        opts = BE2_make_periodic_solver_options(struct( ...
            'Nx', 4, 'Ny', 4, 'dt', 1.0e-3, 'num_steps', 3, ...
            'initial_case', cases(k), 'save_lightweight', false));
        [~, run_info] = BE2_run_periodic_case(opts);
        summary(k).case_name = cases(k);
        summary(k).success = run_info.success;
        summary(k).reason = string(run_info.reason);
        summary(k).completed = run_info.num_steps_completed;
        summary(k).min_q_margin = run_info.min_q_margin;
    end

    disp(struct2table(summary));
end
