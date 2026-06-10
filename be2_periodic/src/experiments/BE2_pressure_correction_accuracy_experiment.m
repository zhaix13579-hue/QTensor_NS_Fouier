function report = BE2_pressure_correction_accuracy_experiment(opts)
%BE2_PRESSURE_CORRECTION_ACCURACY_EXPERIMENT Independent projection smoke test.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    Nx = get_option(opts, 'manufactured_Nx', 16);
    Ny = get_option(opts, 'manufactured_Ny', 16);
    if Nx > 32 || Ny > 32
        error('BE2_pressure_correction_accuracy_experiment:GridTooLarge', ...
            'manufactured projection smoke test is limited to Nx,Ny <= 32.');
    end
    dt_list = get_option(opts, 'manufactured_dt_list', [1.0e-2, 5.0e-3, 2.5e-3, 1.25e-3]);
    dt_list = dt_list(:).';
    tn = get_option(opts, 'manufactured_tn', 0.2);
    rho_s = get_option(opts, 'manufactured_rho_s', 1.1);
    ops = BE2_periodic_operators(Nx, Ny, 2*pi, 2*pi);

    n = numel(dt_list);
    outputs = cell(n, 1);
    errors = init_errors(n);
    max_div_after = NaN(1, n);
    max_div_before = NaN(1, n);
    pressure_mean = NaN(1, n);
    for k = 1:n
        params = BE2_default_params(struct('dt', dt_list(k), 'rho_s', rho_s));
        outputs{k} = BE2_pressure_correction_manufactured_step( ...
            tn, dt_list(k), ops, params, opts);
        errors = set_errors(errors, outputs{k}.error, k);
        max_div_after(k) = outputs{k}.div_vprojected_l2;
        max_div_before(k) = outputs{k}.div_vtilde_l2;
        pressure_mean(k) = outputs{k}.pressure_mean;
    end
    orders = BE2_estimate_temporal_order(errors, dt_list);
    roundoff_floor = get_option(opts, 'manufactured_roundoff_floor', 1.0e-11);
    is_roundoff = max(errors.v_l2) < roundoff_floor && max(errors.p_zero_mean_l2) < roundoff_floor;

    report = struct();
    report.experiment_name = 'pressure_correction_manufactured_velocity';
    report.Nx = Nx;
    report.Ny = Ny;
    report.dt_list = dt_list;
    report.tn = tn;
    report.errors = errors;
    report.orders = orders;
    report.outputs = outputs;
    report.max_div_vtilde_l2 = max_div_before;
    report.max_div_vprojected_l2 = max_div_after;
    report.pressure_mean = pressure_mean;
    report.is_roundoff_limited = is_roundoff;
    report.projection_exact_to_roundoff = is_roundoff && max(max_div_after) < 1.0e-10;
    report.velocity_order_interpretation = interpret_velocity(report);
    report.notes = make_notes(report);
end

function errors = init_errors(n)
    names = {'v_l2', 'v_linf', 'p_zero_mean_l2', 'gradp_l2', 'div_v_l2'};
    errors = struct();
    for k = 1:numel(names)
        errors.(names{k}) = NaN(1, n);
    end
end

function errors = set_errors(errors, err, idx)
    names = fieldnames(errors);
    for k = 1:numel(names)
        errors.(names{k})(idx) = err.(names{k});
    end
end

function text = interpret_velocity(report)
    if report.projection_exact_to_roundoff
        text = 'non_informative_machine_precision_projection_exact';
        return;
    end
    order = last_finite(report.orders.v_l2);
    if isfinite(order) && order > 1.8
        text = 'projection_velocity_error_second_order_or_better';
    elseif isfinite(order)
        text = 'projection_velocity_error_below_second_order';
    else
        text = 'projection_velocity_error_order_unresolved';
    end
end

function text = make_notes(report)
    if report.projection_exact_to_roundoff
        text = 'projection recovered manufactured velocity/pressure to roundoff; not a main BE2 solver convergence claim';
    else
        text = 'projection manufactured test is finite; inspect orders and spatial resolution';
    end
end

function value = last_finite(x)
    value = NaN;
    idx = find(isfinite(x), 1, 'last');
    if ~isempty(idx)
        value = x(idx);
    end
end

function value = get_option(s, name, fallback)
    value = fallback;
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = s.(name);
    end
end
