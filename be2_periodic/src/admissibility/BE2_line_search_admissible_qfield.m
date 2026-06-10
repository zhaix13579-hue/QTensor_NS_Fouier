function [q_trial, alpha, ls_info] = BE2_line_search_admissible_qfield(q_base, q_proposed, opts)
%BE2_LINE_SEARCH_ADMISSIBLE_QFIELD Backtrack until q_trial is admissible.
%   q_trial = q_base + alpha * (q_proposed - q_base).  This routine never
%   projects q_proposed; it only returns a point on the line segment.
    if nargin < 3 || isempty(opts)
        opts = struct();
    end
    opts = BE2_default_options(opts);
    validate_inputs(q_base, q_proposed);

    alpha = 1.0;
    q_trial = q_proposed;
    alpha_history = zeros(opts.picard_max_line_search, 1);
    success = false;
    final_admissibility = struct();

    for k = 1:opts.picard_max_line_search
        q_trial = q_base + alpha .* (q_proposed - q_base);
        [ok, info] = BE2_is_qfield_admissible(q_trial, opts);
        alpha_history(k) = alpha;
        final_admissibility = info;
        if ok
            success = true;
            break;
        end
        alpha = 0.5 * alpha;
        if alpha < opts.picard_min_alpha
            break;
        end
    end

    if ~success
        q_trial = q_base + alpha .* (q_proposed - q_base);
        [~, final_admissibility] = BE2_is_qfield_admissible(q_trial, opts);
    end

    ls_info = struct();
    ls_info.success = success;
    ls_info.alpha = alpha;
    ls_info.iterations = nnz(alpha_history > 0);
    ls_info.alpha_history = alpha_history(alpha_history > 0);
    ls_info.final_admissibility = final_admissibility;
    if success
        ls_info.reason = 'accepted';
    else
        ls_info.reason = 'minimum_alpha_reached';
    end
end

function validate_inputs(q_base, q_proposed)
    if ndims(q_base) ~= 3 || size(q_base, 3) ~= 5
        error('BE2_line_search_admissible_qfield:InvalidBase', ...
            'q_base must be Ny-by-Nx-by-5.');
    end
    if ~isequal(size(q_base), size(q_proposed))
        error('BE2_line_search_admissible_qfield:SizeMismatch', ...
            'q_proposed must match q_base size.');
    end
end
