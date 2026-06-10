function audit = BE2_startup_parameter_compatibility_audit(params, opts)
%BE2_STARTUP_PARAMETER_COMPATIBILITY_AUDIT Check FFT startup parameter regime.
%   The Round 28 FFT first-order startup follows the normalized C++ kernel,
%   which has no explicit c/zeta/I22/m0 factors.  This experiment-layer audit
%   records a warning when those parameters are not in the normalized regime.
    if nargin < 1 || isempty(params)
        params = struct();
    end
    if nargin < 2 || isempty(opts)
        opts = struct(); %#ok<NASGU>
    end
    params = BE2_default_params(params);

    names = {'c', 'zeta', 'I22', 'm0'};
    expected = [1, 1, 1, 1];
    values = [params.c, params.zeta, params.I22, params.m0];
    tol = 1.0e-14;
    diffs = abs(values - expected);
    incompatible = diffs > tol;

    audit = struct();
    audit.source = 'fft_first_order_startup_parameter_audit';
    audit.normalized_reference_values = struct('c', 1, 'zeta', 1, ...
        'I22', 1, 'm0', 1);
    audit.values = struct('c', params.c, 'zeta', params.zeta, ...
        'I22', params.I22, 'm0', params.m0);
    audit.is_reference_compatible = ~any(incompatible);
    audit.warning = '';
    audit.warning_fields = names(incompatible);
    if any(incompatible)
        audit.warning = ['FFT first-order startup uses the normalized C++ ', ...
            'kernel without explicit c/zeta/I22/m0 factors; current ', ...
            'experiment parameters are not normalized-reference compatible'];
    end
end
