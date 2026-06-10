function policy = BE2_diagnostic_sampling_policy(opts)
%BE2_DIAGNOSTIC_SAMPLING_POLICY Define diagnostic-output sampling behavior.
%   Safety checks are still evaluated on the full per-step history.
    if nargin < 1 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    stride = max(1, round(double(opts.diagnostic_sampling_stride)));
    policy = struct();
    policy.stride = stride;
    policy.sample_every_step = stride == 1;
    policy.affects_saved_output_only = true;
    policy.safety_checks_every_step = true;
    policy.failure_detection_every_step = true;
    policy.pressure_diagnostic_only = true;
    policy.production_validated = false;
end
