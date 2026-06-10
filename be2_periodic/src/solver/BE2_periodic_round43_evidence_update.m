function archive43 = BE2_periodic_round43_evidence_update(opts)
%BE2_PERIODIC_ROUND43_EVIDENCE_UPDATE Write Round 43 evidence update.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    solver_opts = BE2_make_periodic_solver_options(opts);
    status = BE2_periodic_multi_round_status_from_artifacts([], solver_opts);
    case16long = get_value(opts, 'case16long', struct());
    case32ext = get_value(opts, 'case32ext', struct());
    trend = get_value(opts, 'trend', struct());

    archive43 = struct();
    archive43.n8_extended_long_run_status = infer_status_from_round42();
    archive43.n16_bounded_long_run_status = get_value(case16long, ...
        'status', "not_found");
    archive43.n32_archive_status = status.n32_status;
    archive43.n32_capped_extended_status = get_value(case32ext, ...
        'status', "not_found");
    archive43.cross_grid_trend_status = get_value(trend, ...
        'conclusion', "not_found");
    archive43.production_candidate_periodic_solver = true;
    archive43.production_validated = false;
    archive43.pressure_diagnostic_only = true;
    archive43.status = status;
    archive43.markdown_path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_round43_evidence_update.md');
    archive43.mat_path = fullfile(solver_opts.export_dir, ...
        'periodic_solver_round43_evidence_update.mat');

    write_archive_markdown(archive43);
    save(archive43.mat_path, 'archive43');
end

function write_archive_markdown(archive43)
    fid = fopen(archive43.markdown_path, 'w');
    if fid < 0
        error('BE2_periodic_round43_evidence_update:OpenFailed', ...
            'could not open %s.', archive43.markdown_path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Periodic BE2 Round 43 Evidence Update\n\n');
    fprintf(fid, 'The periodic BE2 solver remains a production-candidate ');
    fprintf(fid, 'workflow with L2 manufactured verification, MATLAB ');
    fprintf(fid, 'BFGS+LineSearch closure, bounded n8/n16/n32 evidence, ');
    fprintf(fid, 'restart-chain, stress-matrix, and extended bounded ');
    fprintf(fid, 'long-run evidence. It remains not fully ');
    fprintf(fid, 'production-validated because true long-time, true ');
    fprintf(fid, 'large-grid, broad parameter, and Dirichlet/LGL ');
    fprintf(fid, 'validations remain outside the completed scope.\n\n');
    fprintf(fid, 'Pressure is diagnostic-only.\n\n');
    fields = {'n8_extended_long_run_status', ...
        'n16_bounded_long_run_status', 'n32_archive_status', ...
        'n32_capped_extended_status', 'cross_grid_trend_status', ...
        'production_candidate_periodic_solver', 'production_validated', ...
        'pressure_diagnostic_only'};
    for k = 1:numel(fields)
        fprintf(fid, '- `%s`: %s\n', fields{k}, ...
            value_text(get_value(archive43, fields{k}, [])));
    end
    fprintf(fid, '\n## Limitations\n\n');
    fprintf(fid, '- Cross-grid diagnostics are not a spatial convergence experiment.\n');
    fprintf(fid, '- True long-time validation remains outside this update.\n');
    fprintf(fid, '- True large-grid validation remains outside this update.\n');
    fprintf(fid, '- Broad parameter validation remains outside this update.\n');
    fprintf(fid, '- Dirichlet/LGL validation remains outside this update.\n');
end

function status = infer_status_from_round42()
    root = project_root();
    path = fullfile(root, 'reports', 'round42_results.mat');
    status = "not_found";
    if exist(path, 'file') ~= 2
        return;
    end
    data = load(path, 'long2');
    if isfield(data, 'long2')
        status = string(get_value(data.long2, 'conclusion', status));
    end
end

function root = project_root()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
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
