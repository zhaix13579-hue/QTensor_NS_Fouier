function varargout = BE2_periodic_timed_function_call(fun, prof, stage, varargin)
%BE2_PERIODIC_TIMED_FUNCTION_CALL Time a function without changing outputs.
    if ~isa(fun, 'function_handle')
        error('BE2_periodic_timed_function_call:InvalidFunction', ...
            'fun must be a function handle.');
    end
    t_call = tic;
    try
        [varargout{1:nargout}] = fun(varargin{:});
    catch err
        elapsed = toc(t_call);
        BE2_periodic_profile_accumulator(prof, 'record', stage, elapsed);
        rethrow(err);
    end
    elapsed = toc(t_call);
    BE2_periodic_profile_accumulator(prof, 'record', stage, elapsed);
end
