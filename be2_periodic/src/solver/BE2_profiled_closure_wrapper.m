function closure_profiled = BE2_profiled_closure_wrapper(closure_fun, prof, opts)
%BE2_PROFILED_CLOSURE_WRAPPER Wrap coarse closure construction timing.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    if ~isa(closure_fun, 'function_handle')
        error('BE2_profiled_closure_wrapper:InvalidFunction', ...
            'closure_fun must be a function handle.');
    end
    if ~prof.enabled || ~opts.profile_closure
        closure_profiled = closure_fun;
    else
        closure_profiled = @(varargin) closure_call(closure_fun, prof, ...
            varargin{:});
    end
end

function varargout = closure_call(closure_fun, prof, varargin)
    t_closure = tic;
    [varargout{1:nargout}] = closure_fun(varargin{:});
    elapsed = toc(t_closure);
    BE2_periodic_profile_accumulator(prof, 'record', ...
        'closure_total', elapsed);
end
