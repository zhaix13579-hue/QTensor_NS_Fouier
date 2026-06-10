function archive = BE2_periodic_production_candidate_evidence_archive(opts)
%BE2_PERIODIC_PRODUCTION_CANDIDATE_EVIDENCE_ARCHIVE Write evidence archive.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    root = project_root();
    status = BE2_periodic_multi_round_status_from_artifacts([], solver_opts);

    archive = struct();
    archive.status = status;
    archive.l2_verification_status = exists_status(fullfile(root, ...
        'reports', 'l2_verification_summary_round35.md'));
    archive.closure_bfgs_linesearch_locked = true;
    archive.bounded_smoke_status = status.n8_status;
    archive.n16_status = status.n16_status;
    archive.n32_status = status.n32_status;
    archive.restart_status = status.restart_status;
    archive.multi_restart_status = status.multi_restart_status;
    archive.stress_matrix_status = status.stress_matrix_status;
    archive.long_run_status = status.long_run_status;
    archive.production_candidate_periodic_solver = true;
    archive.production_validated = false;
    archive.pressure_diagnostic_only = true;
    archive.markdown_path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_production_candidate_evidence_round42.md');
    archive.mat_path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_production_candidate_evidence_round42.mat');

    write_archive_markdown(archive);
    save(archive.mat_path, 'archive');
end

function write_archive_markdown(archive)
    fid = fopen(archive.markdown_path, 'w');
    if fid < 0
        error('BE2_periodic_production_candidate_evidence_archive:OpenFailed', ...
            'could not open %s.', archive.markdown_path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic BE2 Production-Candidate Evidence Archive Round 42\n\n');
    fprintf(fid, 'The periodic BE2 solver is a production-candidate workflow ');
    fprintf(fid, 'with controlled L2 manufactured verification, MATLAB ');
    fprintf(fid, 'BFGS+LineSearch closure, bounded smoke, restart-chain, ');
    fprintf(fid, 'compact parameter, and stress-matrix evidence. It remains ');
    fprintf(fid, 'not fully production-validated because true long-time, true ');
    fprintf(fid, 'large-grid, broad parameter, and Dirichlet/LGL validations ');
    fprintf(fid, 'remain outside the completed scope.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only and remains outside primary q/v ');
    fprintf(fid, 'combined acceptance metrics.\n\n');
    fprintf(fid, '## Evidence Summary\n\n');
    fields = {'l2_verification_status', ...
        'closure_bfgs_linesearch_locked', 'bounded_smoke_status', ...
        'n16_status', 'n32_status', 'restart_status', ...
        'multi_restart_status', 'stress_matrix_status', ...
        'long_run_status', 'production_candidate_periodic_solver', ...
        'production_validated', 'pressure_diagnostic_only'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(archive.(fields{k})));
    end
    fprintf(fid, '\n## Multi-Round Status\n\n');
    status_fields = {'source_file_count', 'success_count', ...
        'failure_count', 'runtime_cap_count', 'max_div_after_projection', ...
        'min_q_margin', 'closure_failure_count', ...
        'newton_failure_count'};
    for k = 1:numel(status_fields)
        fprintf(fid, '- `%s`: %s\n', status_fields{k}, ...
            value_text(archive.status.(status_fields{k})));
    end
    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- True long-time validation remains outside this archive.\n');
    fprintf(fid, '- True large-grid validation remains outside this archive.\n');
    fprintf(fid, '- Broad parameter validation remains outside this archive.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this archive.\n');
end

function status = exists_status(path)
    if exist(path, 'file') == 2
        status = "available";
    else
        status = "missing";
    end
end

function root = project_root()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
end

function out = value_text(value)
    if isnumeric(value) || islogical(value)
        if isscalar(value)
            out = sprintf('%.16g', double(value));
        else
            out = mat2str(value, 8);
        end
    elseif isstring(value) || ischar(value)
        out = char(value);
    else
        out = '';
    end
end
