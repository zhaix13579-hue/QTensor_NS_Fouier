function JdU = BE2_apply_jvp_operator_periodic(op, dU)
%BE2_APPLY_JVP_OPERATOR_PERIODIC Apply matrix-free analytic coupled JVP op.
    if ~isstruct(op) || ~isfield(op, 'apply') || ~isa(op.apply, 'function_handle')
        error('BE2_apply_jvp_operator_periodic:InvalidOperator', ...
            'op must contain an apply function handle.');
    end
    if ~isfield(op, 'size') || numel(op.size) ~= 2
        error('BE2_apply_jvp_operator_periodic:InvalidOperatorSize', ...
            'op.size must be a two-entry vector.');
    end
    if ~isvector(dU) || numel(dU) ~= op.size(2)
        error('BE2_apply_jvp_operator_periodic:InvalidDirection', ...
            'dU must be a vector of length op.size(2).');
    end
    JdU = op.apply(dU(:));
end
