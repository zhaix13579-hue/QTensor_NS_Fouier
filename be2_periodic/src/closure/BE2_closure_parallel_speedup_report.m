function report = BE2_closure_parallel_speedup_report(pbench32, opts)
%BE2_CLOSURE_PARALLEL_SPEEDUP_REPORT Summarize Round 51 closure speedup.
    if nargin < 2 || isempty(opts)
        opts = struct();
    end
    report = struct();
    report.recommendation = pbench32.recommendation;
    report.reason = pbench32.reason;
    report.interface_note = pbench32.interface_note;
    report.max_speedup_excluding_pool = max_finite(pbench32.speedup_excluding_pool);
    report.max_speedup_including_pool = max_finite(pbench32.speedup_including_pool);
    report.min_closure_rel_error = min_finite(pbench32.closure_rel_error);
    report.equivalence_pass_rate = mean(double([pbench32.rows.equivalence_pass]));
    report.production_validated = false;
    report.pressure_diagnostic_only = true;
    out_dir = fullfile(get_value(opts, 'export_dir', default_export_dir()), ...
        'round51');
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end
    report.path = fullfile(out_dir, 'closure_parallel_speedup_report.md');
    write_md(report.path, report);
end

function write_md(path, report)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_closure_parallel_speedup_report:OpenFailed', ...
            'could not open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '# Round 51 closure 并行速度报告\n\n');
    fprintf(fid, '- `recommendation`: %s\n', char(report.recommendation));
    fprintf(fid, '- `reason`: %s\n', char(report.reason));
    fprintf(fid, '- `interface_note`: %s\n', char(report.interface_note));
    fprintf(fid, '- `max_speedup_excluding_pool`: %.16g\n', ...
        report.max_speedup_excluding_pool);
    fprintf(fid, '- `max_speedup_including_pool`: %.16g\n', ...
        report.max_speedup_including_pool);
    fprintf(fid, '- `equivalence_pass_rate`: %.16g\n', ...
        report.equivalence_pass_rate);
    fprintf(fid, '- `production_validated`: false\n');
    fprintf(fid, '- `pressure_diagnostic_only`: true\n');
end

function value = max_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = max(x);
    end
end

function value = min_finite(x)
    x = x(isfinite(x));
    if isempty(x)
        value = NaN;
    else
        value = min(x);
    end
end

function out = default_export_dir()
    here = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(here));
    out = fullfile(root, 'reports');
end

function value = get_value(s, name, default_value)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    else
        value = default_value;
    end
end
