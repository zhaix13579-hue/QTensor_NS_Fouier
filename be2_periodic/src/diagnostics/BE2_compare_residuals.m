function cmp = BE2_compare_residuals(actual, expected, opts)
%BE2_COMPARE_RESIDUALS Compare residual arrays with absolute/relative tolerances.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = set_default(opts, 'abs_tol', 1.0e-11);
    opts = set_default(opts, 'rel_tol', 1.0e-10);

    if ~isequal(size(actual), size(expected))
        error('BE2_compare_residuals:SizeMismatch', ...
            'actual and expected residuals must have the same size.');
    end

    diff = actual(:) - expected(:);
    cmp = struct();
    cmp.absolute_error = norm(diff, inf);
    cmp.relative_error = norm(diff, 2) / max(1, norm(expected(:), 2));
    cmp.abs_tol = opts.abs_tol;
    cmp.rel_tol = opts.rel_tol;
    cmp.passed = cmp.absolute_error <= opts.abs_tol || cmp.relative_error <= opts.rel_tol;
end

function s = set_default(s, name, value)
    if ~isfield(s, name) || isempty(s.(name))
        s.(name) = value;
    end
end
