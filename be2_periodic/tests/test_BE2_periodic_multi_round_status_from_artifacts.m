function diag = test_BE2_periodic_multi_round_status_from_artifacts()
%TEST_BE2_PERIODIC_MULTI_ROUND_STATUS_FROM_ARTIFACTS Round 42 status reader.
    out = fullfile(tempdir, 'be2_round42_multi_round_status');
    if exist(out, 'dir') ~= 7
        mkdir(out);
    end
    csv_path = fullfile(out, 'synthetic_status.csv');
    fid = fopen(csv_path, 'w');
    fprintf(fid, ['case_name,Nx,Ny,num_steps_requested,' ...
        'num_steps_completed,success,reason,conclusion,' ...
        'max_div_after_projection,min_q_margin,' ...
        'closure_failure_count,newton_failure_count\n']);
    fprintf(fid, ['synthetic_n4,4,4,2,2,1,completed,' ...
        'bounded_long_run_passed,1e-7,0.3,0,0\n']);
    fclose(fid);
    md_path = fullfile(out, 'synthetic_status.md');
    fid = fopen(md_path, 'w');
    fprintf(fid, 'periodic_solver_status = production_candidate_periodic_solver\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n');
    fclose(fid);

    status = BE2_periodic_multi_round_status_from_artifacts( ...
        {csv_path, md_path}, struct('export_dir', out));
    required = {'source_file_count', 'success_count', 'failure_count', ...
        'runtime_cap_count', 'max_div_after_projection', 'min_q_margin', ...
        'closure_failure_count', 'newton_failure_count', 'n4_status', ...
        'n8_status', 'n16_status', 'n32_status', 'restart_status', ...
        'multi_restart_status', 'stress_matrix_status', 'long_run_status', ...
        'production_candidate_periodic_solver', 'production_validated', ...
        'pressure_diagnostic_only', 'report_path'};
    require_fields(status, required);
    if status.source_file_count ~= 2 || status.success_count ~= 1 || ...
            status.failure_count ~= 0 || status.n4_status ~= "passed" || ...
            status.n32_status ~= "not_found"
        error('test_BE2_periodic_multi_round_status_from_artifacts:BadStatus', ...
            'synthetic status was not summarized correctly.');
    end
    if ~status.production_candidate_periodic_solver || ...
            status.production_validated || ~status.pressure_diagnostic_only
        error('test_BE2_periodic_multi_round_status_from_artifacts:BadPolicy', ...
            'status policy fields are incorrect.');
    end

    diag = struct();
    diag.source_file_count = status.source_file_count;
    diag.success_count = status.success_count;
    diag.n4_status = status.n4_status;
    diag.n32_status = status.n32_status;
    diag.production_validated = status.production_validated;
end

function require_fields(s, names)
    for k = 1:numel(names)
        if ~isfield(s, names{k})
            error('test_BE2_periodic_multi_round_status_from_artifacts:MissingField', ...
                'missing %s.', names{k});
        end
    end
end
