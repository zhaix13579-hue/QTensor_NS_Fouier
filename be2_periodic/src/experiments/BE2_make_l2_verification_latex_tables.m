function tex = BE2_make_l2_verification_latex_tables(report, exports, opts)
%BE2_MAKE_L2_VERIFICATION_LATEX_TABLES Export Round 35 LaTeX tables.
%   Reporting/export-only helper.  Primary tables exclude pressure pass/fail.
    if nargin < 1 || isempty(report)
        report = BE2_complete_scheme_full_parameter_startup_L2_experiment(struct());
    end
    if nargin < 2 || isempty(exports)
        exports = BE2_export_l2_verification_tables(report, struct());
    end
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    out_dir = get_output_dir(exports, opts);
    if exist(out_dir, 'dir') ~= 7
        mkdir(out_dir);
    end

    tex = struct();
    tex.experiment_only = true;
    tex.pressure_diagnostic_only = true;
    tex.paths = struct();
    tex.paths.primary_orders = fullfile(out_dir, 'l2_verification_primary_orders_table.tex');
    tex.paths.acceptance = fullfile(out_dir, 'l2_verification_acceptance_table.tex');
    tex.paths.pressure_diagnostics = fullfile(out_dir, ...
        'l2_verification_pressure_diagnostics_table.tex');

    write_primary_orders_tex(exports.primary_order_table, exports.acceptance_table, ...
        tex.paths.primary_orders);
    write_acceptance_tex(exports.acceptance_table, tex.paths.acceptance);
    write_pressure_tex(exports.pressure_diagnostic_table, tex.paths.pressure_diagnostics);

    tex.primary_orders_table = fileread(tex.paths.primary_orders);
    tex.acceptance_table = fileread(tex.paths.acceptance);
    tex.pressure_diagnostics_table = fileread(tex.paths.pressure_diagnostics);
end

function write_primary_orders_tex(T, A, path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_l2_verification_latex_tables:CannotWrite', ...
            'failed to open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Primary L2 order table. Pressure is excluded.\n');
    fprintf(fid, '\\begin{tabular}{lrrrrr}\\hline\n');
    fprintf(fid, 'Case & $q$ & $v$ & $\\tilde v$ & combined & Pass \\\\\\hline\n');
    cases = unique(T.case_name, 'stable');
    for k = 1:numel(cases)
        idx = find(strcmp(T.case_name, cases{k}), 1, 'last');
        aidx = find(strcmp(A.case_name, cases{k}), 1, 'last');
        if isempty(aidx)
            pass = false;
        else
            pass = A.primary_L2_pass(aidx);
        end
        fprintf(fid, '%s & %.6f & %.6f & %.6f & %.6f & %s \\\\\n', ...
            escape_tex(cases{k}), T.q_l2_order(idx), T.v_l2_order(idx), ...
            T.vtilde_l2_order(idx), T.combined_qv_l2_order(idx), ...
            pass_text(pass));
    end
    fprintf(fid, '\\hline\\end{tabular}\n');
end

function write_acceptance_tex(T, path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_l2_verification_latex_tables:CannotWrite', ...
            'failed to open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Primary L2 acceptance table. No pressure pass/fail column.\n');
    fprintf(fid, '\\begin{tabular}{lrrrr}\\hline\n');
    fprintf(fid, 'Case & $q$ pass & $v$ pass & combined pass & primary pass \\\\\\hline\n');
    for k = 1:height(T)
        fprintf(fid, '%s & %s & %s & %s & %s \\\\\n', ...
            escape_tex(T.case_name{k}), pass_text(T.q_L2_pass(k)), ...
            pass_text(T.v_L2_pass(k)), pass_text(T.combined_qv_L2_pass(k)), ...
            pass_text(T.primary_L2_pass(k)));
    end
    fprintf(fid, '\\hline\\end{tabular}\n');
end

function write_pressure_tex(T, path)
    fid = fopen(path, 'w');
    if fid < 0
        error('BE2_make_l2_verification_latex_tables:CannotWrite', ...
            'failed to open %s.', path);
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Pressure diagnostics only. Not used for primary L2 pass/fail.\n');
    fprintf(fid, '\\begin{tabular}{lrrr}\\hline\n');
    fprintf(fid, 'Case & $dt$ & $p$ L2 & $\\nabla p$ L2 \\\\\\hline\n');
    for k = 1:height(T)
        fprintf(fid, '%s & %.6g & %.6e & %.6e \\\\\n', ...
            escape_tex(T.case_name{k}), T.dt(k), T.p_zero_mean_l2(k), ...
            T.gradp_l2(k));
    end
    fprintf(fid, '\\hline\\end{tabular}\n');
end

function text = pass_text(tf)
    if tf
        text = 'pass';
    else
        text = 'fail';
    end
end

function out = escape_tex(in)
    out = strrep(char(in), '_', '\_');
end

function out_dir = get_output_dir(exports, opts)
    if isstruct(opts) && isfield(opts, 'l2_export_output_dir') && ...
            ~isempty(opts.l2_export_output_dir)
        out_dir = opts.l2_export_output_dir;
    elseif isstruct(exports) && isfield(exports, 'output_dir')
        out_dir = exports.output_dir;
    else
        root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
        out_dir = fullfile(root, 'reports');
    end
end
