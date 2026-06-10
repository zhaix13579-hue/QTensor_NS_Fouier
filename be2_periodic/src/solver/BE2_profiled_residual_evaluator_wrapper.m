function res_profiled = BE2_profiled_residual_evaluator_wrapper( ...
        resfun, prof, opts)
%BE2_PROFILED_RESIDUAL_EVALUATOR_WRAPPER Wrap residual evaluation timing.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ~isa(resfun, 'function_handle')
        error('BE2_profiled_residual_evaluator_wrapper:InvalidFunction', ...
            'resfun must be a function handle.');
    end
    if ~prof.enabled || ~opts.profile_residual
        res_profiled = resfun;
    else
        res_profiled = @(varargin) residual_call(resfun, prof, varargin{:});
    end
end

function varargout = residual_call(resfun, prof, varargin)
    t_res = tic;
    [varargout{1:nargout}] = resfun(varargin{:});
    elapsed = toc(t_res);
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'residual_evaluation', elapsed);
    if nargout >= 1 && ~isempty(varargout)
        R = varargout{1};
        BE2_periodic_profile_accumulator(prof, 'metadata', ...
            struct('note', sprintf('residual_norm %.6e', norm(R(:), 2))));
    end
end
