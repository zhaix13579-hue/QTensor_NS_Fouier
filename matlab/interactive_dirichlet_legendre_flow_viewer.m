function viewer = interactive_dirichlet_legendre_flow_viewer(trajectory_filename, opts)
%INTERACTIVE_DIRICHLET_LEGENDRE_FLOW_VIEWER  Time-slider viewer for BE data.
%
% Usage:
%   interactive_dirichlet_legendre_flow_viewer
%   interactive_dirichlet_legendre_flow_viewer('trajectory_dirichlet_legendre_steps')
%   interactive_dirichlet_legendre_flow_viewer(struct('frame_stride', 1))
%
% The viewer loads the valid saved frames into memory once, then every
% slider update uses qv_history(:, step+1) from RAM:
%   1. largest Q eigenvalue with principal director segments,
%   2. velocity magnitude with in-plane velocity directions,
%   3. biaxiality contour,
%   4. max |div(v)| time history,
% plus an optional sampled energy curve if analysis_dirichlet_legendre/
% diagnostics.csv is available.

    if nargin < 1 || isempty(trajectory_filename)
        trajectory_filename = 'trajectory_dirichlet_legendre_steps';
    end
    if nargin == 1 && isstruct(trajectory_filename)
        opts = trajectory_filename;
        trajectory_filename = 'trajectory_dirichlet_legendre_steps';
    elseif nargin < 2 || isempty(opts)
        opts = struct();
    end

    opts = local_set_default(opts, 'frame_stride', 1);
    opts = local_set_default(opts, 'director_stride', 1);
    opts = local_set_default(opts, 'velocity_stride', 1);
    opts = local_set_default(opts, 'velocity_arrow_scale', 1.2);
    opts = local_set_default(opts, 'max_scan_frames', 19000);
    opts = local_set_default(opts, 'visible', true);

    opts.frame_stride = local_positive_integer(opts.frame_stride, 'frame_stride');
    opts.director_stride = local_positive_integer(opts.director_stride, 'director_stride');
    opts.velocity_stride = local_positive_integer(opts.velocity_stride, 'velocity_stride');
    opts.velocity_arrow_scale = local_positive_scalar(opts.velocity_arrow_scale, 'velocity_arrow_scale');
    opts.max_scan_frames = local_positive_integer(opts.max_scan_frames, 'max_scan_frames');

    if exist(trajectory_filename, 'file') ~= 2 && exist(trajectory_filename, 'dir') ~= 7
        error('interactive_dirichlet_legendre_flow_viewer:MissingFile', ...
            'Trajectory file or directory not found: %s.', trajectory_filename);
    end

    [qv_history, meta, dt, completed_step] = local_load_trajectory_to_memory(trajectory_filename);
    n = double(meta.n);
    Length = double(meta.Length);
    if completed_step <= 0
        error('interactive_dirichlet_legendre_flow_viewer:NoFrames', ...
            'Trajectory completed_step is %g.', completed_step);
    end

    ops = BE_legendre_operators(n, Length);
    steps = unique([0:opts.frame_stride:completed_step, completed_step]);
    times = steps * dt;
    num_frames = numel(steps);

    fprintf('Interactive viewer for %s\n', trajectory_filename);
    fprintf('completed_step = %d, final time = %.6g, shown frames = %d\n', ...
        completed_step, completed_step * dt, num_frames);
    history_info = whos('qv_history');
    fprintf('Loaded saved frames into memory, class = %s, memory = %.1f MB\n', ...
        class(qv_history), history_info.bytes / 1024^2);
    fprintf('Scanning frames for display limits and max |div(v)| history...\n');
    [limits, divergence_history] = local_scan_display_limits( ...
        qv_history, steps, times, ops, opts.max_scan_frames);
    energy_curve = local_load_energy_curve();

    frame_idx = 1;
    frame = local_load_frame(qv_history, steps(frame_idx), times(frame_idx), ops);

    visible_state = 'off';
    if opts.visible
        visible_state = 'on';
    end

    fig = figure('Name', 'Dirichlet Legendre Q-tensor, velocity, and divergence viewer', ...
        'NumberTitle', 'off', 'Color', 'w', 'Visible', visible_state, ...
        'Units', 'normalized', 'Position', [0.06, 0.06, 0.88, 0.86]);

    ax_lambda = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', [0.055, 0.56, 0.40, 0.36]);
    lambda_handle = local_draw_filled_contour(ax_lambda, ops.x, ops.y, ...
        frame.lambda1, limits.lambda1, 64);
    hold(ax_lambda, 'on');
    director_handle = local_draw_directors(ax_lambda, ops.x, ops.y, ...
        frame.director_x, frame.director_y, opts.director_stride);
    colormap(ax_lambda, jet(256));
    colorbar(ax_lambda);
    axis(ax_lambda, 'equal');
    axis(ax_lambda, 'tight');
    xlabel(ax_lambda, 'x');
    ylabel(ax_lambda, 'y');
    lambda_title = title(ax_lambda, local_lambda_title(frame));

    ax_velocity = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', [0.545, 0.56, 0.40, 0.36]);
    speed_handle = imagesc(ax_velocity, ops.x, ops.y, frame.speed);
    set(ax_velocity, 'YDir', 'normal');
    clim(ax_velocity, limits.speed);
    hold(ax_velocity, 'on');
    velocity_handle = local_draw_velocity_quiver(ax_velocity, ops.x, ops.y, ...
        frame.v1, frame.v2, opts.velocity_stride, opts.velocity_arrow_scale);
    colormap(ax_velocity, parula(256));
    colorbar(ax_velocity);
    axis(ax_velocity, 'equal');
    axis(ax_velocity, 'tight');
    xlabel(ax_velocity, 'x');
    ylabel(ax_velocity, 'y');
    velocity_title = title(ax_velocity, local_velocity_title(frame));

    ax_biaxiality = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', [0.055, 0.245, 0.40, 0.25]);
    biaxiality_handle = local_draw_biaxiality_contour(ax_biaxiality, ops.x, ops.y, ...
        frame.biaxiality);
    colormap(ax_biaxiality, turbo(256));
    colorbar(ax_biaxiality);
    axis(ax_biaxiality, 'equal');
    axis(ax_biaxiality, 'tight');
    xlabel(ax_biaxiality, 'x');
    ylabel(ax_biaxiality, 'y');
    biaxiality_title = title(ax_biaxiality, local_biaxiality_title(frame));

    ax_divergence = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', [0.545, 0.245, 0.40, 0.25]);
    divergence_plot = local_draw_divergence_history(ax_divergence, divergence_history, frame_idx);

    ax_energy = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', [0.08, 0.135, 0.84, 0.075]);
    energy_marker = local_draw_energy_curve(ax_energy, energy_curve, frame.step, frame.time);

    if num_frames > 1
        slider_step = [1 / (num_frames - 1), min(100 / (num_frames - 1), 1)];
    else
        slider_step = [1, 1];
    end
    slider = uicontrol('Parent', fig, 'Style', 'slider', ...
        'Units', 'normalized', 'Position', [0.12, 0.055, 0.64, 0.040], ...
        'Min', 1, 'Max', num_frames, 'Value', frame_idx, ...
        'SliderStep', slider_step);
    label = uicontrol('Parent', fig, 'Style', 'text', ...
        'Units', 'normalized', 'Position', [0.79, 0.036, 0.17, 0.075], ...
        'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
        'FontSize', 11, 'String', local_frame_label(frame_idx, num_frames, frame));

    if num_frames == 1
        set(slider, 'Enable', 'off');
    end

    updating = false;
    set(slider, 'Callback', @local_slider_callback);
    addlistener(slider, 'ContinuousValueChange', @local_slider_callback);

    viewer = struct();
    viewer.figure = fig;
    viewer.slider = slider;
    viewer.steps = steps;
    viewer.times = times;
    viewer.divergence_history = divergence_history;
    viewer.loaded_history_size = size(qv_history);
    viewer.loaded_history_class = class(qv_history);
    viewer.options = opts;
    viewer.update_by_index = @local_update_frame;

    fprintf('Ready. Drag the slider to inspect the nearest shown time level.\n');

    function local_slider_callback(src, ~)
        idx = round(get(src, 'Value'));
        idx = max(1, min(num_frames, idx));
        set(src, 'Value', idx);
        local_update_frame(idx);
    end

    function local_update_frame(idx)
        if updating || idx == frame_idx
            return;
        end
        updating = true;
        cleanup = onCleanup(@() local_clear_updating()); %#ok<NASGU>

        frame_idx = idx;
        frame = local_load_frame(qv_history, steps(frame_idx), times(frame_idx), ops);

        local_delete_graphics(lambda_handle);
        local_delete_graphics(director_handle);
        lambda_handle = local_draw_filled_contour(ax_lambda, ops.x, ops.y, ...
            frame.lambda1, limits.lambda1, 64);
        hold(ax_lambda, 'on');
        director_handle = local_draw_directors(ax_lambda, ops.x, ops.y, ...
            frame.director_x, frame.director_y, opts.director_stride);

        set(speed_handle, 'CData', frame.speed);
        local_update_velocity_quiver(velocity_handle, ops.x, ops.y, ...
            frame.v1, frame.v2, opts.velocity_stride, opts.velocity_arrow_scale);

        local_delete_graphics(biaxiality_handle);
        biaxiality_handle = local_draw_biaxiality_contour(ax_biaxiality, ops.x, ops.y, ...
            frame.biaxiality);

        lambda_title.String = local_lambda_title(frame);
        velocity_title.String = local_velocity_title(frame);
        biaxiality_title.String = local_biaxiality_title(frame);
        local_update_divergence_history_marker(divergence_plot, divergence_history, frame_idx);
        local_update_energy_marker(energy_marker, energy_curve, frame.step, frame.time);
        label.String = local_frame_label(frame_idx, num_frames, frame);
        drawnow limitrate;
    end

    function local_clear_updating()
        updating = false;
    end
end

function opts = local_set_default(opts, name, value)
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = value;
    end
end

function value = local_positive_integer(value, name)
    if ~isscalar(value) || ~isfinite(value) || value < 1
        error('interactive_dirichlet_legendre_flow_viewer:BadOption', ...
            '%s must be a finite scalar >= 1.', name);
    end
    value = round(value);
end

function value = local_positive_scalar(value, name)
    if ~isscalar(value) || ~isfinite(value) || value <= 0
        error('interactive_dirichlet_legendre_flow_viewer:BadOption', ...
            '%s must be a finite scalar > 0.', name);
    end
end

function [qv_history, meta, dt, completed_step] = local_load_trajectory_to_memory(source)
    if exist(source, 'dir') == 7
        meta_file = fullfile(source, 'metadata.mat');
        if exist(meta_file, 'file') ~= 2
            error('interactive_dirichlet_legendre_flow_viewer:MissingMetadata', ...
                'metadata.mat not found in step-file directory: %s.', source);
        end
        sm = load(meta_file, 'metadata');
        metadata = sm.metadata;
        meta = metadata.user_meta;
        dt = double(metadata.dt);
        completed_step = BE_stepfile_find_latest(source);

        [qv0, ~, ~, ~] = BE_stepfile_read_frame(source, 0);
        qv_history = zeros(numel(qv0), completed_step + 1);
        qv_history(:, 1) = qv0;
        fprintf('Loading step files from %s ...\n', source);
        for s = 1:completed_step
            [qv, ~, ~, ~] = BE_stepfile_read_frame(source, s);
            qv_history(:, s + 1) = qv;
            if s == completed_step || mod(s, 500) == 0
                fprintf('  loaded step %d/%d\n', s, completed_step);
            end
        end
    else
        m = matfile(source);
        meta = m.meta;
        dt = double(m.dt);
        completed_step = double(m.completed_step);
        fprintf('Loading valid trajectory frames from MAT file...\n');
        qv_history = m.qv_history(:, 1:(completed_step + 1));
    end
end

function [limits, divergence_history] = local_scan_display_limits(qv_history, steps, times, ops, max_scan_frames)
    scan_idx = unique(round(linspace(1, numel(steps), min(max_scan_frames, numel(steps)))));
    scan_mask = false(numel(steps), 1);
    scan_mask(scan_idx) = true;
    lambda_min = inf;
    lambda_max = -inf;
    speed_max = 0;
    divergence_max_abs_all = zeros(numel(steps), 1);
    divergence_max_abs_interior = zeros(numel(steps), 1);
    interior_mask = ops.interior_mask;

    for k = 1:numel(steps)
        step = steps(k);
        qv = double(qv_history(:, step + 1));
        F = local_state_to_fields(qv, ops.n);
        v1 = F(:, :, 6);
        v2 = F(:, :, 7);
        v3 = F(:, :, 8);
        speed = sqrt(v1 .^ 2 + v2 .^ 2 + v3 .^ 2);
        divergence = local_velocity_divergence(v1, v2, ops);

        speed_max = max(speed_max, max(speed(:)));
        abs_divergence = abs(divergence);
        divergence_max_abs_all(k) = max(abs_divergence(:));
        divergence_max_abs_interior(k) = max(abs_divergence(interior_mask));

        if scan_mask(k)
            lambda1 = local_largest_eigenvalue_from_fields(F);
            lambda_min = min(lambda_min, min(lambda1(:)));
            lambda_max = max(lambda_max, max(lambda1(:)));
        end

        if k == 1 || k == numel(steps) || mod(k, 500) == 0
            fprintf('  scanned %d/%d frames (step %d)\n', k, numel(steps), step);
        end
    end

    limits.lambda1 = local_padded_limits([lambda_min, lambda_max]);
    if speed_max <= 0
        speed_max = 1;
    end
    limits.speed = [0, 1.04 * speed_max];
    divergence_history = struct();
    divergence_history.step = steps(:);
    divergence_history.time = times(:);
    % The pressure projection is an interior incompressibility correction.
    % Plot interior max as the primary curve, while retaining the full-grid
    % value as a boundary-artifact diagnostic.
    divergence_history.max_abs = divergence_max_abs_interior(:);
    divergence_history.max_abs_all = divergence_max_abs_all(:);
    divergence_history.max_abs_interior = divergence_max_abs_interior(:);
    divergence_history.min_value = min(divergence_max_abs_interior);
    divergence_history.max_value = max(divergence_max_abs_interior);
    divergence_history.interior_min_value = min(divergence_max_abs_interior);
    divergence_history.interior_max_value = max(divergence_max_abs_interior);
end

function frame = local_load_frame(qv_history, step, time, ops)
    qv = double(qv_history(:, step + 1));
    F = local_state_to_fields(qv, ops.n);
    [lambda1, lambda2, lambda3, director_x, director_y] = local_q_eigen_fields(F);

    tr_q2 = lambda1 .^ 2 + lambda2 .^ 2 + lambda3 .^ 2;
    tr_q3 = lambda1 .^ 3 + lambda2 .^ 3 + lambda3 .^ 3;
    biaxiality = zeros(ops.n, ops.n);
    active = tr_q2 > 10 * eps;
    biaxiality(active) = 1 - 6 * tr_q3(active) .^ 2 ./ tr_q2(active) .^ 3;
    biaxiality = min(1, max(0, real(biaxiality)));

    v1 = F(:, :, 6);
    v2 = F(:, :, 7);
    v3 = F(:, :, 8);
    speed = sqrt(v1 .^ 2 + v2 .^ 2 + v3 .^ 2);
    divergence = local_velocity_divergence(v1, v2, ops);

    frame = struct();
    frame.step = step;
    frame.time = time;
    frame.lambda1 = lambda1;
    frame.lambda2 = lambda2;
    frame.lambda3 = lambda3;
    frame.director_x = director_x;
    frame.director_y = director_y;
    frame.biaxiality = biaxiality;
    frame.v1 = v1;
    frame.v2 = v2;
    frame.v3 = v3;
    frame.speed = speed;
    frame.divergence = divergence;
    frame.speed_max = max(speed(:));
    abs_divergence = abs(divergence);
    frame.divergence_max_abs = max(abs_divergence(ops.interior_mask));
    frame.divergence_max_abs_interior = frame.divergence_max_abs;
    frame.divergence_max_abs_all = max(abs_divergence(:));
    frame.lambda_min = min(lambda3(:));
    frame.lambda_max = max(lambda1(:));
    frame.biaxiality_max = max(biaxiality(:));
end

function F = local_state_to_fields(qv, n)
    F = zeros(n, n, 8);
    for comp = 1:8
        F(:, :, comp) = reshape(qv(comp:8:end), n, n);
    end
end

function divergence = local_velocity_divergence(v1, v2, ops)
    divergence = v1 * ops.Dx.' + ops.Dy * v2;
end

function lambda1 = local_largest_eigenvalue_from_fields(F)
    q1 = F(:, :, 1);
    q2 = F(:, :, 2);
    q3 = F(:, :, 3);
    q4 = F(:, :, 4);
    q5 = F(:, :, 5);

    a11 = 2 * q1 / 3;
    a22 = -q1 / 3 + q2;
    a33 = -q1 / 3 - q2;
    a12 = q3 / 2;
    a13 = q4 / 2;
    a23 = q5 / 2;

    p2 = a11 .^ 2 + a22 .^ 2 + a33 .^ 2 ...
        + 2 * (a12 .^ 2 + a13 .^ 2 + a23 .^ 2);
    p = sqrt(p2 / 6);
    det_q = a11 .* (a22 .* a33 - a23 .^ 2) ...
        - a12 .* (a12 .* a33 - a13 .* a23) ...
        + a13 .* (a12 .* a23 - a22 .* a13);

    lambda1 = zeros(size(p));
    active = p > 1.0e-14;
    r = zeros(size(p));
    r(active) = det_q(active) ./ (2 * p(active) .^ 3);
    r = max(min(r, 1), -1);
    lambda1(active) = 2 * p(active) .* cos(acos(r(active)) / 3);
end

function [lambda1, lambda2, lambda3, director_x, director_y] = local_q_eigen_fields(F)
    n = size(F, 1);
    lambda1 = zeros(n, n);
    lambda2 = zeros(n, n);
    lambda3 = zeros(n, n);
    director_x = zeros(n, n);
    director_y = zeros(n, n);

    q1 = F(:, :, 1);
    q2 = F(:, :, 2);
    q3 = F(:, :, 3);
    q4 = F(:, :, 4);
    q5 = F(:, :, 5);

    for row = 1:n
        for col = 1:n
            Q = [ 2 * q1(row, col) / 3, q3(row, col) / 2, q4(row, col) / 2; ...
                  q3(row, col) / 2, q2(row, col) - q1(row, col) / 3, q5(row, col) / 2; ...
                  q4(row, col) / 2, q5(row, col) / 2, -q2(row, col) - q1(row, col) / 3 ];
            [V, D] = eig(Q);
            [vals, order] = sort(real(diag(D)), 'descend');
            v = real(V(:, order(1)));
            [~, sign_idx] = max(abs(v));
            if v(sign_idx) < 0
                v = -v;
            end
            lambda1(row, col) = vals(1);
            lambda2(row, col) = vals(2);
            lambda3(row, col) = vals(3);
            director_x(row, col) = v(1);
            director_y(row, col) = v(2);
        end
    end
end

function contour_handle = local_draw_filled_contour(ax, x, y, field, limits, levels)
    hold(ax, 'on');
    [~, contour_handle] = contourf(ax, x, y, field, levels, 'LineStyle', 'none');
    clim(ax, limits);
    grid(ax, 'on');
    box(ax, 'on');
end

function contour_handle = local_draw_biaxiality_contour(ax, x, y, biaxiality)
    levels = linspace(0, 1, 49);
    hold(ax, 'on');
    [~, contour_handle] = contourf(ax, x, y, biaxiality, levels, 'LineStyle', 'none');
    clim(ax, [0, 1]);
    grid(ax, 'on');
    box(ax, 'on');
end

function local_delete_graphics(handles)
    if isempty(handles)
        return;
    end
    delete(handles(isgraphics(handles)));
end

function director_handle = local_draw_directors(ax, x, y, director_x, director_y, stride)
    [X, Y] = meshgrid(x, y);
    X = X(1:stride:end, 1:stride:end);
    Y = Y(1:stride:end, 1:stride:end);
    director_x = director_x(1:stride:end, 1:stride:end);
    director_y = director_y(1:stride:end, 1:stride:end);

    grid_steps = [abs(diff(x(:))); abs(diff(y(:)))];
    grid_steps = grid_steps(grid_steps > 0);
    if isempty(grid_steps)
        half_length = 0.02;
    else
        half_length = 0.38 * min(grid_steps);
    end

    projected_norm = hypot(director_x, director_y);
    valid = projected_norm > 1.0e-12;
    if ~any(valid(:))
        director_handle = gobjects(0);
        return;
    end

    ux = nan(size(director_x));
    uy = nan(size(director_y));
    ux(valid) = director_x(valid) ./ projected_norm(valid);
    uy(valid) = director_y(valid) ./ projected_norm(valid);

    x_segments = [X(valid) - half_length * ux(valid), ...
                  X(valid) + half_length * ux(valid), ...
                  nan(nnz(valid), 1)].';
    y_segments = [Y(valid) - half_length * uy(valid), ...
                  Y(valid) + half_length * uy(valid), ...
                  nan(nnz(valid), 1)].';

    shadow = line(ax, x_segments(:), y_segments(:), ...
        'Color', [1, 1, 1], 'LineWidth', 1.8, ...
        'HitTest', 'off', 'PickableParts', 'none', 'Clipping', 'on');
    foreground = line(ax, x_segments(:), y_segments(:), ...
        'Color', [0, 0, 0], 'LineWidth', 0.7, ...
        'HitTest', 'off', 'PickableParts', 'none', 'Clipping', 'on');
    director_handle = [shadow; foreground];
end

function quiver_handle = local_draw_velocity_quiver(ax, x, y, v1, v2, stride, arrow_scale)
    [X, Y, U, V] = local_velocity_quiver_data(x, y, v1, v2, stride, arrow_scale);
    shadow = quiver(ax, X, Y, U, V, 0, ...
        'Color', [1, 1, 1], 'LineWidth', 2.3, 'MaxHeadSize', 1.0, ...
        'HitTest', 'off', 'PickableParts', 'none');
    foreground = quiver(ax, X, Y, U, V, 0, ...
        'Color', [0, 0, 0], 'LineWidth', 1.1, 'MaxHeadSize', 1.0, ...
        'HitTest', 'off', 'PickableParts', 'none');
    quiver_handle = [shadow; foreground];
end

function local_update_velocity_quiver(quiver_handle, x, y, v1, v2, stride, arrow_scale)
    [X, Y, U, V] = local_velocity_quiver_data(x, y, v1, v2, stride, arrow_scale);
    valid_handles = quiver_handle(isgraphics(quiver_handle));
    set(valid_handles, 'XData', X, 'YData', Y, 'UData', U, 'VData', V);
end

function [X, Y, U, V] = local_velocity_quiver_data(x, y, v1, v2, stride, arrow_scale)
    [X, Y] = meshgrid(x, y);
    X = X(1:stride:end, 1:stride:end);
    Y = Y(1:stride:end, 1:stride:end);
    U = v1(1:stride:end, 1:stride:end);
    V = v2(1:stride:end, 1:stride:end);
    mag = hypot(U, V);
    max_mag = max(mag(:));
    if max_mag <= 0
        U(:) = nan;
        V(:) = nan;
        return;
    end

    valid = mag > max_mag * 1.0e-10;
    arrow_length = arrow_scale * stride * local_typical_grid_spacing(x, y);
    U_scaled = nan(size(U));
    V_scaled = nan(size(V));
    U_scaled(valid) = arrow_length * U(valid) ./ mag(valid);
    V_scaled(valid) = arrow_length * V(valid) ./ mag(valid);

    X = X - 0.5 * U_scaled;
    Y = Y - 0.5 * V_scaled;
    U = U_scaled;
    V = V_scaled;
end

function spacing = local_typical_grid_spacing(x, y)
    grid_steps = [abs(diff(x(:))); abs(diff(y(:)))];
    grid_steps = grid_steps(grid_steps > 0);
    if isempty(grid_steps)
        spacing = 0.05;
    else
        spacing = median(grid_steps);
    end
end

function energy_curve = local_load_energy_curve()
    candidates = {fullfile('analysis_dirichlet_legendre', 'diagnostics.csv'), 'diagnostics.csv'};
    energy_curve = struct('available', false, 'time', [], 'step', [], 'energy', []);
    for k = 1:numel(candidates)
        if exist(candidates{k}, 'file') ~= 2
            continue;
        end
        T = readtable(candidates{k});
        names = lower(string(T.Properties.VariableNames));
        time_col = find(names == "time", 1);
        step_col = find(names == "step", 1);
        energy_col = find(names == "energy_total" | names == "energy", 1);
        if isempty(time_col) || isempty(step_col) || isempty(energy_col)
            continue;
        end
        energy_curve.available = true;
        energy_curve.time = T{:, time_col};
        energy_curve.step = T{:, step_col};
        energy_curve.energy = T{:, energy_col};
        return;
    end
end

function plot_handles = local_draw_divergence_history(ax, divergence_history, frame_idx)
    cla(ax);
    plot_handles = struct();
    plot_handles.line = plot(ax, divergence_history.time, divergence_history.max_abs_interior, ...
        'Color', [0.45, 0.10, 0.10], 'LineWidth', 1.4, 'DisplayName', 'interior max');
    hold(ax, 'on');
    plot_handles.line_all = plot(ax, divergence_history.time, divergence_history.max_abs_all, ...
        '--', 'Color', [0.25, 0.25, 0.25], 'LineWidth', 1.0, 'DisplayName', 'all-grid max');

    marker_x = divergence_history.time(frame_idx);
    marker_y = divergence_history.max_abs_interior(frame_idx);
    plot_handles.marker = plot(ax, marker_x, marker_y, 'o', ...
        'MarkerFaceColor', [0.95, 0.35, 0.12], ...
        'MarkerEdgeColor', [0, 0, 0], 'MarkerSize', 7, 'DisplayName', 'current interior');

    xlabel(ax, 'time');
    ylabel(ax, 'max |div(v)|');
    plot_handles.title = title(ax, local_divergence_history_title(divergence_history, frame_idx));
    legend(ax, 'Location', 'best');
    grid(ax, 'on');
    box(ax, 'on');
    xlim(ax, local_padded_limits(divergence_history.time));
    ylim(ax, local_padded_limits([divergence_history.max_abs_interior; divergence_history.max_abs_all]));
end

function local_update_divergence_history_marker(plot_handles, divergence_history, frame_idx)
    marker_x = divergence_history.time(frame_idx);
    marker_y = divergence_history.max_abs_interior(frame_idx);
    if isgraphics(plot_handles.marker)
        set(plot_handles.marker, 'XData', marker_x, 'YData', marker_y);
    end
    if isgraphics(plot_handles.title)
        plot_handles.title.String = local_divergence_history_title(divergence_history, frame_idx);
    end
end

function text = local_divergence_history_title(divergence_history, frame_idx)
    current_int = divergence_history.max_abs_interior(frame_idx);
    current_all = divergence_history.max_abs_all(frame_idx);
    text = sprintf('max |div(v)|: interior = %.3e, all-grid = %.3e', ...
        current_int, current_all);
end

function marker = local_draw_energy_curve(ax, energy_curve, step, time)
    cla(ax);
    if ~energy_curve.available
        text(ax, 0.5, 0.5, 'Run analyze_dirichlet_legendre_trajectory for the sampled energy curve.', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        axis(ax, 'off');
        marker = gobjects(0);
        return;
    end

    plot(ax, energy_curve.time, energy_curve.energy, ...
        'Color', [0.10, 0.25, 0.50], 'LineWidth', 1.2);
    hold(ax, 'on');
    [marker_x, marker_y] = local_energy_marker_position(energy_curve, step, time);
    marker = plot(ax, marker_x, marker_y, 'o', ...
        'MarkerFaceColor', [0.95, 0.35, 0.12], 'MarkerEdgeColor', [0, 0, 0], ...
        'MarkerSize', 7);
    xlabel(ax, 'time');
    ylabel(ax, 'sampled E');
    title(ax, sprintf('Sampled energy marker: t = %.6g, E = %.12g', marker_x, marker_y));
    grid(ax, 'on');
    box(ax, 'on');
    xlim(ax, local_padded_limits(energy_curve.time));
    ylim(ax, local_padded_limits(energy_curve.energy));
end

function local_update_energy_marker(marker, energy_curve, step, time)
    if ~energy_curve.available || ~isgraphics(marker)
        return;
    end
    [marker_x, marker_y] = local_energy_marker_position(energy_curve, step, time);
    set(marker, 'XData', marker_x, 'YData', marker_y);
    title(get(marker, 'Parent'), ...
        sprintf('Sampled energy marker: t = %.6g, E = %.12g', marker_x, marker_y));
end

function [marker_x, marker_y] = local_energy_marker_position(energy_curve, step, time)
    if ~isempty(energy_curve.step)
        [~, idx] = min(abs(energy_curve.step - step));
    else
        [~, idx] = min(abs(energy_curve.time - time));
    end
    marker_x = energy_curve.time(idx);
    marker_y = energy_curve.energy(idx);
end

function text = local_lambda_title(frame)
    text = sprintf('lambda_1(Q) and directors, step = %d, t = %.6g', ...
        frame.step, frame.time);
end

function text = local_velocity_title(frame)
    text = sprintf('|v| and in-plane velocity direction, max |v| = %.3e', ...
        frame.speed_max);
end

function text = local_biaxiality_title(frame)
    text = sprintf('Biaxiality, max = %.3e', frame.biaxiality_max);
end

function text = local_frame_label(idx, num_frames, frame)
    text = sprintf('frame %d/%d\nstep %d\nt = %.6g', ...
        idx, num_frames, frame.step, frame.time);
end

function limits = local_padded_limits(values)
    values = values(:);
    values = values(isfinite(values));
    if isempty(values)
        limits = [0, 1];
        return;
    end
    lo = min(values);
    hi = max(values);
    if lo == hi
        pad = max(1, abs(lo)) * 1.0e-6;
    else
        pad = 0.04 * (hi - lo);
    end
    limits = [lo - pad, hi + pad];
end
