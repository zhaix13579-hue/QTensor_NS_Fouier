function plot_data = BE2_make_l2_verification_plot_data(report, exports, opts)
%BE2_MAKE_L2_VERIFICATION_PLOT_DATA Export Round 35 plotting data.
%   Produces data only; it does not generate figures.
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

    T = exports.primary_error_table(:, {'case_name', 'dt', 'q_l2', ...
        'v_l2', 'vtilde_l2', 'combined_qv_l2'});
    ref = NaN(height(T), 1);
    cases = unique(T.case_name, 'stable');
    for c = 1:numel(cases)
        idx = find(strcmp(T.case_name, cases{c}));
        if ~isempty(idx)
            base = T.combined_qv_l2(idx(1)) / max(T.dt(idx(1)).^2, eps);
            ref(idx) = base .* T.dt(idx).^2;
        end
    end
    T.reference_slope_dt2 = ref;

    plot_data = struct();
    plot_data.experiment_only = true;
    plot_data.primary_plot_data = T;
    plot_data.pressure_excluded_from_primary_plot_data = true;
    plot_data.paths = struct();
    plot_data.paths.mat = fullfile(out_dir, 'l2_verification_plot_data.mat');
    plot_data.paths.csv = fullfile(out_dir, 'l2_verification_plot_data.csv');

    writetable(T, plot_data.paths.csv);
    save(plot_data.paths.mat, 'plot_data', 'T');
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
