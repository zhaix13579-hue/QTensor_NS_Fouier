function summary = analyze_dirichlet_legendre_trajectory(opts)
%ANALYZE_DIRICHLET_LEGENDRE_TRAJECTORY  Post-process a saved BE/Q-tensor run.
%
% The script reads trajectory_dirichlet_legendre_steps by default, recomputes standard
% Beris--Edwards / Qian--Sheng style diagnostics from the saved states, and
% exports figures plus CSV summaries under analysis_dirichlet_legendre/.
%
% Example:
%   analyze_dirichlet_legendre_trajectory
%   analyze_dirichlet_legendre_trajectory(struct('diagnostic_stride', 50))

    if nargin < 1
        opts = struct();
    end

    opts = set_default(opts, 'trajectory_filename', 'trajectory_dirichlet_legendre_steps');
    opts = set_default(opts, 'output_dir', 'analysis_dirichlet_legendre');
    opts = set_default(opts, 'diagnostic_stride', 100);
    opts = set_default(opts, 'director_stride', 3);
    opts = set_default(opts, 'snapshot_steps', []);
    opts = set_default(opts, 'max_snapshots', 5);
    opts = set_default(opts, 'export_figures', true);

    params = default_model_parameters();

    if exist(opts.trajectory_filename, 'file') ~= 2 && exist(opts.trajectory_filename, 'dir') ~= 7
        error('Trajectory file or directory not found: %s', opts.trajectory_filename);
    end

    if exist(opts.output_dir, 'dir') ~= 7
        mkdir(opts.output_dir);
    end

    [meta, dt, completed_step] = local_trajectory_info(opts.trajectory_filename);
    n = double(meta.n);
    Length = double(meta.Length);

    if completed_step <= 0
        error('Trajectory reports completed_step = %g; nothing to analyze.', completed_step);
    end

    ops = BE_legendre_operators(n, Length);

    if isempty(opts.snapshot_steps)
        snapshot_steps = unique(round(linspace(0, completed_step, opts.max_snapshots)));
    else
        snapshot_steps = unique(round(opts.snapshot_steps(:).'));
        snapshot_steps = snapshot_steps(snapshot_steps >= 0 & snapshot_steps <= completed_step);
    end

    diagnostic_steps = unique([0:opts.diagnostic_stride:completed_step, completed_step, snapshot_steps]);
    diagnostic_steps = diagnostic_steps(:);
    nt = numel(diagnostic_steps);

    fprintf('Analyzing %s\n', opts.trajectory_filename);
    fprintf('completed_step = %d, dt = %.6g, n = %d, Length = %.6g\n', ...
        completed_step, dt, n, Length);
    fprintf('diagnostic frames = %d, snapshot frames = %d\n', nt, numel(snapshot_steps));

    rows = initialize_diagnostic_rows(nt);
    snapshots = struct();

    for k = 1:nt
        step = diagnostic_steps(k);
        [qv, ~] = BE_trajectory_read_frame(opts.trajectory_filename, step);
        diag = compute_state_diagnostics(qv, ops, params);

        rows.step(k) = step;
        rows.time(k) = step * dt;
        rows.energy_total(k) = diag.energy.total;
        rows.energy_kinetic(k) = diag.energy.kinetic;
        rows.energy_entropy(k) = diag.energy.entropy;
        rows.energy_bulk_c02(k) = diag.energy.bulk_c02;
        rows.energy_elastic_c21(k) = diag.energy.elastic_c21;
        rows.energy_elastic_c22(k) = diag.energy.elastic_c22;
        rows.energy_elastic_c24(k) = diag.energy.elastic_c24;
        rows.lambda_min(k) = diag.lambda_min;
        rows.lambda_max(k) = diag.lambda_max;
        rows.admissibility_margin_low(k) = diag.admissibility_margin_low;
        rows.admissibility_margin_high(k) = diag.admissibility_margin_high;
        rows.scalar_order_min(k) = diag.scalar_order_min;
        rows.scalar_order_mean(k) = diag.scalar_order_mean;
        rows.scalar_order_max(k) = diag.scalar_order_max;
        rows.biaxiality_mean(k) = diag.biaxiality_mean;
        rows.biaxiality_max(k) = diag.biaxiality_max;
        rows.speed_l2(k) = diag.speed_l2;
        rows.speed_max(k) = diag.speed_max;

        if ismember(step, snapshot_steps)
            field_name = sprintf('step_%06d', step);
            snapshots.(field_name) = diag;
            snapshots.(field_name).step = step;
            snapshots.(field_name).time = step * dt;
        end

        if k == 1 || mod(k, 10) == 0 || k == nt
            fprintf('analysis frame %d/%d (step %d, t = %.6g)\n', k, nt, step, step * dt);
        end
    end

    diagnostics = struct2table(rows);
    csv_file = fullfile(opts.output_dir, 'diagnostics.csv');
    writetable(diagnostics, csv_file);

    summary = make_summary(diagnostics, opts, params, completed_step, dt, n, Length, snapshot_steps);
    save(fullfile(opts.output_dir, 'analysis_summary.mat'), 'summary', 'diagnostics', 'snapshots');
    write_markdown_report(summary, opts, diagnostics);

    if opts.export_figures
        export_all_figures(diagnostics, snapshots, ops, opts);
    end

    fprintf('Wrote diagnostics to %s\n', csv_file);
    fprintf('Wrote report to %s\n', fullfile(opts.output_dir, 'analysis_report.md'));
end

function opts = set_default(opts, name, value)
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = value;
    end
end

function [meta, dt, completed_step] = local_trajectory_info(source)
    if exist(source, 'dir') == 7
        meta_file = fullfile(source, 'metadata.mat');
        if exist(meta_file, 'file') ~= 2
            error('metadata.mat not found in step-file directory: %s', source);
        end
        sm = load(meta_file, 'metadata');
        metadata = sm.metadata;
        meta = metadata.user_meta;
        dt = double(metadata.dt);
        completed_step = BE_stepfile_find_latest(source);
    else
        m = matfile(source);
        meta = m.meta;
        dt = double(m.dt);
        completed_step = double(m.completed_step);
    end
end

function params = default_model_parameters()
    params.c02 = 13.111739244;
    params.c21 = 1.6e-3;
    params.c22 = 2.0e-3;
    params.c24 = 1.5e-3;
    params.rhos = 1;
end

function rows = initialize_diagnostic_rows(nt)
    names = {'step', 'time', 'energy_total', 'energy_kinetic', 'energy_entropy', ...
        'energy_bulk_c02', 'energy_elastic_c21', 'energy_elastic_c22', ...
        'energy_elastic_c24', 'lambda_min', 'lambda_max', ...
        'admissibility_margin_low', 'admissibility_margin_high', ...
        'scalar_order_min', 'scalar_order_mean', 'scalar_order_max', ...
        'biaxiality_mean', 'biaxiality_max', 'speed_l2', 'speed_max'};
    rows = struct();
    for k = 1:numel(names)
        rows.(names{k}) = NaN(nt, 1);
    end
end

function diag = compute_state_diagnostics(qv, ops, params)
    n = ops.n;
    F = state_to_fields(qv, n);
    [Fx, Fy] = BE_legendre_derivatives(F, ops);

    q1 = F(:, :, 1); q2 = F(:, :, 2); q3 = F(:, :, 3);
    q4 = F(:, :, 4); q5 = F(:, :, 5);
    v1 = F(:, :, 6); v2 = F(:, :, 7); v3 = F(:, :, 8);

    q1_x = Fx(:, :, 1); q2_x = Fx(:, :, 2); q3_x = Fx(:, :, 3);
    q4_x = Fx(:, :, 4); q5_x = Fx(:, :, 5);
    q1_y = Fy(:, :, 1); q2_y = Fy(:, :, 2); q3_y = Fy(:, :, 3);
    q4_y = Fy(:, :, 4); q5_y = Fy(:, :, 5);

    gradient_xx = 2 / 3 * q1_x .^ 2 + 2 * q2_x .^ 2 + 1 / 2 * q3_x .^ 2 ...
        + 1 / 2 * q4_x .^ 2 + 1 / 2 * q5_x .^ 2;
    gradient_yy = 2 / 3 * q1_y .^ 2 + 2 * q2_y .^ 2 + 1 / 2 * q3_y .^ 2 ...
        + 1 / 2 * q4_y .^ 2 + 1 / 2 * q5_y .^ 2;
    gradient_xy = 2 / 3 * q1_x .* q1_y + 2 * q2_x .* q2_y + 1 / 2 * q3_x .* q3_y ...
        + 1 / 2 * q4_x .* q4_y + 1 / 2 * q5_x .* q5_y;
    norm_Q = 2 / 3 * q1 .^ 2 + 2 * q2 .^ 2 + 1 / 2 * q3 .^ 2 ...
        + 1 / 2 * q4 .^ 2 + 1 / 2 * q5 .^ 2;
    xi_2 = reshape(Quasi_entropy2(qv), n, n);

    kinetic_density = 1 / 2 * params.rhos * (v1 .^ 2 + v2 .^ 2 + v3 .^ 2);
    entropy_density = xi_2;
    bulk_c02_density = -1 / 2 * params.c02 * norm_Q;
    elastic_c21_density = 1 / 2 * params.c21 * (gradient_xx + gradient_yy);
    elastic_c22_density = 1 / 2 * params.c22 * (4 / 9 * q1_x .* q1_x ...
        + 1 / 4 * q3_x .* q3_x + 1 / 4 * q4_x .* q4_x ...
        + 2 / 3 * q1_x .* q3_y - 1 / 3 * q3_x .* q1_y + q3_x .* q2_y ...
        + 1 / 2 * q4_x .* q5_y + 1 / 4 * q3_y .* q3_y + 1 / 9 * q1_y .* q1_y ...
        - 2 / 3 * q1_y .* q2_y + q2_y .* q2_y + 1 / 4 * q5_y .* q5_y);
    elastic_c24_density = 1 / 2 * params.c24 * (2 / 3 * q1 .* gradient_xx ...
        - 1 / 3 * q1 .* gradient_yy + q2 .* gradient_yy + q3 .* gradient_xy);

    w = ops.w2d;
    energy = struct();
    energy.kinetic = weighted_sum(kinetic_density, w);
    energy.entropy = weighted_sum(entropy_density, w);
    energy.bulk_c02 = weighted_sum(bulk_c02_density, w);
    energy.elastic_c21 = weighted_sum(elastic_c21_density, w);
    energy.elastic_c22 = weighted_sum(elastic_c22_density, w);
    energy.elastic_c24 = weighted_sum(elastic_c24_density, w);
    energy.total = energy.kinetic + energy.entropy + energy.bulk_c02 ...
        + energy.elastic_c21 + energy.elastic_c22 + energy.elastic_c24;

    [lambda1, lambda2, lambda3, director_x, director_y] = q_eigen_fields(F);
    lambda_min = min(lambda3(:));
    lambda_max = max(lambda1(:));

    tr_q2 = lambda1 .^ 2 + lambda2 .^ 2 + lambda3 .^ 2;
    tr_q3 = lambda1 .^ 3 + lambda2 .^ 3 + lambda3 .^ 3;
    biaxiality = zeros(n, n);
    mask = tr_q2 > 10 * eps;
    biaxiality(mask) = 1 - 6 * (tr_q3(mask) .^ 2) ./ (tr_q2(mask) .^ 3);
    biaxiality = min(1, max(0, real(biaxiality)));

    scalar_order = 1.5 * lambda1;
    speed = sqrt(v1 .^ 2 + v2 .^ 2 + v3 .^ 2);

    diag = struct();
    diag.energy = energy;
    diag.lambda1 = lambda1;
    diag.lambda2 = lambda2;
    diag.lambda3 = lambda3;
    diag.lambda_min = lambda_min;
    diag.lambda_max = lambda_max;
    diag.admissibility_margin_low = lambda_min + 1 / 3;
    diag.admissibility_margin_high = 2 / 3 - lambda_max;
    diag.scalar_order = scalar_order;
    diag.scalar_order_min = min(scalar_order(:));
    diag.scalar_order_mean = weighted_sum(scalar_order, w) / sum(w(:));
    diag.scalar_order_max = max(scalar_order(:));
    diag.biaxiality = biaxiality;
    diag.biaxiality_mean = weighted_sum(biaxiality, w) / sum(w(:));
    diag.biaxiality_max = max(biaxiality(:));
    diag.speed = speed;
    diag.speed_l2 = sqrt(weighted_sum(speed .^ 2, w));
    diag.speed_max = max(speed(:));
    diag.director_x = director_x;
    diag.director_y = director_y;
    diag.fields = F;
end

function F = state_to_fields(qv, n)
    F = zeros(n, n, 8);
    for comp = 1:8
        F(:, :, comp) = reshape(qv(comp:8:end), n, n);
    end
end

function val = weighted_sum(field, w)
    val = sum(w(:) .* field(:));
end

function [lambda1, lambda2, lambda3, director_x, director_y] = q_eigen_fields(F)
    n = size(F, 1);
    lambda1 = zeros(n, n);
    lambda2 = zeros(n, n);
    lambda3 = zeros(n, n);
    director_x = zeros(n, n);
    director_y = zeros(n, n);

    q1 = F(:, :, 1); q2 = F(:, :, 2); q3 = F(:, :, 3);
    q4 = F(:, :, 4); q5 = F(:, :, 5);

    for row = 1:n
        for col = 1:n
            Q = [ 2 * q1(row, col) / 3, q3(row, col) / 2, q4(row, col) / 2; ...
                  q3(row, col) / 2, q2(row, col) - q1(row, col) / 3, q5(row, col) / 2; ...
                  q4(row, col) / 2, q5(row, col) / 2, -q2(row, col) - q1(row, col) / 3 ];
            [V, D] = eig(Q);
            [vals, order] = sort(real(diag(D)), 'descend');
            v = real(V(:, order(1)));
            lambda1(row, col) = vals(1);
            lambda2(row, col) = vals(2);
            lambda3(row, col) = vals(3);
            director_x(row, col) = v(1);
            director_y(row, col) = v(2);
        end
    end
end

function summary = make_summary(diagnostics, opts, params, completed_step, dt, n, Length, snapshot_steps)
    summary = struct();
    summary.trajectory_filename = opts.trajectory_filename;
    summary.output_dir = opts.output_dir;
    summary.completed_step = completed_step;
    summary.final_time = completed_step * dt;
    summary.dt = dt;
    summary.n = n;
    summary.Length = Length;
    summary.diagnostic_stride = opts.diagnostic_stride;
    summary.snapshot_steps = snapshot_steps;
    summary.model_parameters = params;
    summary.energy_initial = diagnostics.energy_total(1);
    summary.energy_final = diagnostics.energy_total(end);
    summary.energy_drop = diagnostics.energy_total(1) - diagnostics.energy_total(end);
    summary.energy_relative_drop = summary.energy_drop / max(1, abs(diagnostics.energy_total(1)));
    summary.energy_monotone_on_samples = all(diff(diagnostics.energy_total) <= 1e-8 * max(1, abs(summary.energy_initial)));
    summary.lambda_min_over_samples = min(diagnostics.lambda_min);
    summary.lambda_max_over_samples = max(diagnostics.lambda_max);
    summary.min_admissibility_margin = min([diagnostics.admissibility_margin_low; diagnostics.admissibility_margin_high]);
    summary.scalar_order_final_mean = diagnostics.scalar_order_mean(end);
    summary.scalar_order_final_min = diagnostics.scalar_order_min(end);
    summary.scalar_order_final_max = diagnostics.scalar_order_max(end);
    summary.biaxiality_final_mean = diagnostics.biaxiality_mean(end);
    summary.biaxiality_final_max = diagnostics.biaxiality_max(end);
    summary.speed_final_l2 = diagnostics.speed_l2(end);
    summary.speed_final_max = diagnostics.speed_max(end);
end

function write_markdown_report(summary, opts, diagnostics)
    report_file = fullfile(opts.output_dir, 'analysis_report.md');
    fid = fopen(report_file, 'w');
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>

    fprintf(fid, '# Dirichlet Legendre BE/Q-tensor trajectory analysis\n\n');
    fprintf(fid, '## Run metadata\n\n');
    fprintf(fid, '- trajectory: `%s`\n', summary.trajectory_filename);
    fprintf(fid, '- completed step: %d\n', summary.completed_step);
    fprintf(fid, '- final time: %.10g\n', summary.final_time);
    fprintf(fid, '- dt: %.10g\n', summary.dt);
    fprintf(fid, '- grid: n = %d, Length = %.10g\n', summary.n, summary.Length);
    fprintf(fid, '- diagnostic stride: %d saved steps\n\n', summary.diagnostic_stride);

    fprintf(fid, '## Main sampled diagnostics\n\n');
    fprintf(fid, '- sampled total energy: %.12g -> %.12g\n', summary.energy_initial, summary.energy_final);
    fprintf(fid, '- sampled energy drop: %.12g (relative %.6g)\n', ...
        summary.energy_drop, summary.energy_relative_drop);
    fprintf(fid, '- energy monotone on sampled frames: %d\n', summary.energy_monotone_on_samples);
    fprintf(fid, '- Q eigenvalue range on sampled frames: [%.12g, %.12g]\n', ...
        summary.lambda_min_over_samples, summary.lambda_max_over_samples);
    fprintf(fid, '- minimum admissibility margin to (-1/3, 2/3): %.12g\n', ...
        summary.min_admissibility_margin);
    fprintf(fid, '- final scalar order mean/min/max: %.12g / %.12g / %.12g\n', ...
        summary.scalar_order_final_mean, summary.scalar_order_final_min, summary.scalar_order_final_max);
    fprintf(fid, '- final biaxiality mean/max: %.12g / %.12g\n', ...
        summary.biaxiality_final_mean, summary.biaxiality_final_max);
    fprintf(fid, '- final velocity L2/max: %.12g / %.12g\n\n', ...
        summary.speed_final_l2, summary.speed_final_max);

    fprintf(fid, '## Exported files\n\n');
    fprintf(fid, '- `diagnostics.csv`: sampled time histories and energy components.\n');
    fprintf(fid, '- `analysis_summary.mat`: MATLAB summary struct, diagnostics table, and snapshot fields.\n');
    fprintf(fid, '- `01_energy_history.png`: total energy and decomposed components.\n');
    fprintf(fid, '- `02_energy_decay.png`: sampled energy drop relative to the final sampled value.\n');
    fprintf(fid, '- `03_admissibility_eigenvalues.png`: Q eigenvalue bounds and admissibility margins.\n');
    fprintf(fid, '- `04_order_biaxiality_speed_history.png`: scalar order, biaxiality, and velocity histories.\n');
    fprintf(fid, '- `05_snapshots_scalar_director.png`: scalar-order snapshots with principal-director overlay.\n');
    fprintf(fid, '- `06_snapshots_biaxiality.png`: biaxiality snapshots.\n');
    fprintf(fid, '- `07_final_fields.png`: final scalar order, biaxiality, velocity, and lambda_min.\n');
    fprintf(fid, '- `08_centerline_profiles.png`: y near 0 centerline scalar-order profiles.\n\n');

    fprintf(fid, '## Interpretation notes\n\n');
    fprintf(fid, '- `scalar_order = 1.5 * lambda_max(Q)`, matching uniaxial Q = s(nn^T-I/3).\n');
    fprintf(fid, '- biaxiality uses `1 - 6 tr(Q^3)^2 / tr(Q^2)^3`, clamped to [0,1] for plotting.\n');
    fprintf(fid, '- admissibility is checked against the quasi-entropy interval `lambda(Q) in (-1/3, 2/3)`.\n');
    fprintf(fid, '- the trajectory file was preallocated; this report uses `completed_step`, not the preallocated final column.\n\n');

    fprintf(fid, '## Final sampled row\n\n');
    final_row = diagnostics(end, :);
    fprintf(fid, '| quantity | value |\n');
    fprintf(fid, '| --- | ---: |\n');
    fprintf(fid, '| step | %d |\n', final_row.step);
    fprintf(fid, '| time | %.12g |\n', final_row.time);
    fprintf(fid, '| energy_total | %.12g |\n', final_row.energy_total);
    fprintf(fid, '| lambda_min | %.12g |\n', final_row.lambda_min);
    fprintf(fid, '| lambda_max | %.12g |\n', final_row.lambda_max);
    fprintf(fid, '| scalar_order_mean | %.12g |\n', final_row.scalar_order_mean);
    fprintf(fid, '| biaxiality_mean | %.12g |\n', final_row.biaxiality_mean);
    fprintf(fid, '| speed_l2 | %.12g |\n', final_row.speed_l2);
end

function export_all_figures(diagnostics, snapshots, ops, opts)
    plot_energy_history(diagnostics, opts);
    plot_energy_decay(diagnostics, opts);
    plot_admissibility(diagnostics, opts);
    plot_order_biaxiality_speed(diagnostics, opts);
    plot_snapshot_scalar_director(snapshots, ops, opts);
    plot_snapshot_biaxiality(snapshots, ops, opts);
    plot_final_fields(snapshots, ops, opts);
    plot_centerline_profiles(snapshots, ops, opts);
end

function plot_energy_history(T, opts)
    fig = new_fig();
    tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');

    nexttile;
    plot(T.time, T.energy_total, 'k-', 'LineWidth', 1.8);
    xlabel('time'); ylabel('total energy');
    title('Total energy');
    grid on;

    nexttile;
    plot(T.time, T.energy_kinetic, 'LineWidth', 1.2); hold on;
    plot(T.time, T.energy_entropy, 'LineWidth', 1.2);
    plot(T.time, T.energy_bulk_c02, 'LineWidth', 1.2);
    plot(T.time, T.energy_elastic_c21 + T.energy_elastic_c22 + T.energy_elastic_c24, 'LineWidth', 1.2);
    xlabel('time'); ylabel('component integral');
    title('Energy components');
    legend({'kinetic', 'entropy', '-c02 |Q|^2/2', 'elastic total'}, 'Location', 'best');
    grid on;

    export_png(fig, opts, '01_energy_history.png');
end

function plot_energy_decay(T, opts)
    fig = new_fig();
    delta = T.energy_total - T.energy_total(end);
    delta = max(delta, eps(max(abs(T.energy_total))));
    semilogy(T.time, delta, 'LineWidth', 1.8);
    xlabel('time'); ylabel('E(t) - E(final sample)');
    title('Sampled energy relaxation');
    grid on;
    export_png(fig, opts, '02_energy_decay.png');
end

function plot_admissibility(T, opts)
    fig = new_fig();
    tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');

    nexttile;
    plot(T.time, T.lambda_min, 'LineWidth', 1.4); hold on;
    plot(T.time, T.lambda_max, 'LineWidth', 1.4);
    yline(-1 / 3, 'k--', 'LineWidth', 1);
    yline(2 / 3, 'k--', 'LineWidth', 1);
    xlabel('time'); ylabel('Q eigenvalue');
    title('Q eigenvalue admissibility');
    legend({'min lambda', 'max lambda', '-1/3', '2/3'}, 'Location', 'best');
    grid on;

    nexttile;
    plot(T.time, T.admissibility_margin_low, 'LineWidth', 1.4); hold on;
    plot(T.time, T.admissibility_margin_high, 'LineWidth', 1.4);
    yline(0, 'k--', 'LineWidth', 1);
    xlabel('time'); ylabel('margin');
    title('Distance to admissibility boundary');
    legend({'min(lambda)+1/3', '2/3-max(lambda)'}, 'Location', 'best');
    grid on;

    export_png(fig, opts, '03_admissibility_eigenvalues.png');
end

function plot_order_biaxiality_speed(T, opts)
    fig = new_fig();
    tiledlayout(fig, 3, 1, 'TileSpacing', 'compact');

    nexttile;
    plot(T.time, T.scalar_order_min, 'LineWidth', 1.2); hold on;
    plot(T.time, T.scalar_order_mean, 'LineWidth', 1.6);
    plot(T.time, T.scalar_order_max, 'LineWidth', 1.2);
    xlabel('time'); ylabel('S');
    title('Scalar order parameter');
    legend({'min', 'mean', 'max'}, 'Location', 'best');
    grid on;

    nexttile;
    plot(T.time, T.biaxiality_mean, 'LineWidth', 1.6); hold on;
    plot(T.time, T.biaxiality_max, 'LineWidth', 1.2);
    xlabel('time'); ylabel('biaxiality');
    title('Biaxiality');
    legend({'mean', 'max'}, 'Location', 'best');
    grid on;

    nexttile;
    plot(T.time, T.speed_l2, 'LineWidth', 1.6); hold on;
    plot(T.time, T.speed_max, 'LineWidth', 1.2);
    xlabel('time'); ylabel('velocity');
    title('Velocity magnitude');
    legend({'L2', 'max'}, 'Location', 'best');
    grid on;

    export_png(fig, opts, '04_order_biaxiality_speed_history.png');
end

function plot_snapshot_scalar_director(snapshots, ops, opts)
    names = fieldnames(snapshots);
    fig = new_fig();
    tiledlayout(fig, 1, numel(names), 'TileSpacing', 'compact');
    color_limits = snapshot_clim(snapshots, 'scalar_order');

    for k = 1:numel(names)
        snap = snapshots.(names{k});
        nexttile;
        imagesc(ops.x, ops.y, snap.scalar_order);
        set(gca, 'YDir', 'normal');
        axis image tight;
        clim(gca, color_limits);
        colormap(gca, parula);
        hold on;
        overlay_director(ops, snap, opts.director_stride);
        title(sprintf('t = %.3g', snap.time));
        xlabel('x'); ylabel('y');
        colorbar;
    end

    export_png(fig, opts, '05_snapshots_scalar_director.png');
end

function plot_snapshot_biaxiality(snapshots, ops, opts)
    names = fieldnames(snapshots);
    fig = new_fig();
    tiledlayout(fig, 1, numel(names), 'TileSpacing', 'compact');

    for k = 1:numel(names)
        snap = snapshots.(names{k});
        nexttile;
        imagesc(ops.x, ops.y, snap.biaxiality);
        set(gca, 'YDir', 'normal');
        axis image tight;
        clim(gca, [0, 1]);
        colormap(gca, turbo);
        title(sprintf('t = %.3g', snap.time));
        xlabel('x'); ylabel('y');
        colorbar;
    end

    export_png(fig, opts, '06_snapshots_biaxiality.png');
end

function plot_final_fields(snapshots, ops, opts)
    names = fieldnames(snapshots);
    snap = snapshots.(names{end});

    fig = new_fig();
    tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');

    nexttile;
    imagesc(ops.x, ops.y, snap.scalar_order);
    set(gca, 'YDir', 'normal'); axis image tight; colorbar;
    title(sprintf('final S, t = %.3g', snap.time));
    xlabel('x'); ylabel('y');

    nexttile;
    imagesc(ops.x, ops.y, snap.biaxiality);
    set(gca, 'YDir', 'normal'); axis image tight; colorbar; clim(gca, [0, 1]);
    title('final biaxiality');
    xlabel('x'); ylabel('y');

    nexttile;
    imagesc(ops.x, ops.y, snap.speed);
    set(gca, 'YDir', 'normal'); axis image tight; colorbar;
    title('final |v|');
    xlabel('x'); ylabel('y');

    nexttile;
    imagesc(ops.x, ops.y, snap.lambda3);
    set(gca, 'YDir', 'normal'); axis image tight; colorbar;
    title('final min eigenvalue');
    xlabel('x'); ylabel('y');

    export_png(fig, opts, '07_final_fields.png');
end

function plot_centerline_profiles(snapshots, ops, opts)
    names = fieldnames(snapshots);
    [~, row] = min(abs(ops.y));
    fig = new_fig();
    hold on;
    for k = 1:numel(names)
        snap = snapshots.(names{k});
        plot(ops.x, snap.scalar_order(row, :), 'LineWidth', 1.4, ...
            'DisplayName', sprintf('t=%.3g', snap.time));
    end
    xlabel('x at y closest to 0');
    ylabel('S');
    title('Centerline scalar-order profiles');
    legend('Location', 'best');
    grid on;

    export_png(fig, opts, '08_centerline_profiles.png');
end

function overlay_director(ops, snap, stride)
    idx = 1:stride:numel(ops.x);
    X = ops.X(idx, idx);
    Y = ops.Y(idx, idx);
    U = snap.director_x(idx, idx);
    V = snap.director_y(idx, idx);
    L = sqrt(U .^ 2 + V .^ 2);
    mask = L > 10 * eps;
    U(mask) = U(mask) ./ L(mask);
    V(mask) = V(mask) ./ L(mask);

    % Draw headless directors by adding both signs.
    scale = 0.18;
    quiver(X, Y, scale * U, scale * V, 0, 'k', 'LineWidth', 0.7, 'MaxHeadSize', 0.01);
    quiver(X, Y, -scale * U, -scale * V, 0, 'k', 'LineWidth', 0.7, 'MaxHeadSize', 0.01);
end

function clim = snapshot_clim(snapshots, field)
    names = fieldnames(snapshots);
    vals = [];
    for k = 1:numel(names)
        data = snapshots.(names{k}).(field);
        vals = [vals; data(:)]; %#ok<AGROW>
    end
    clim = [min(vals), max(vals)];
    if clim(1) == clim(2)
        clim = clim + [-1, 1] * max(1, abs(clim(1))) * 1e-6;
    end
end

function fig = new_fig()
    fig = figure('Visible', 'off', 'Color', 'w');
    fig.Position(3:4) = [1500, 760];
end

function export_png(fig, opts, filename)
    path = fullfile(opts.output_dir, filename);
    exportgraphics(fig, path, 'Resolution', 220);
    close(fig);
end
