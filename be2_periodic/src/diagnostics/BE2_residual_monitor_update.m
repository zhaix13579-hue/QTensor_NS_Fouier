function mon = BE2_residual_monitor_update(mon, iter, R, terms, alpha, q_adm_info, extra)
%BE2_RESIDUAL_MONITOR_UPDATE Append one residual-monitor record.
%   extra may contain relative_scale, U, div_before_projection,
%   div_after_projection, reason, or converged.  This routine is read-only
%   with respect to R and terms.
    if nargin < 1 || isempty(mon)
        mon = BE2_residual_monitor_init();
    end
    if nargin < 4 || isempty(terms)
        terms = struct();
    end
    if nargin < 5 || isempty(alpha)
        alpha = NaN;
    end
    if nargin < 6 || isempty(q_adm_info)
        q_adm_info = struct();
    end
    if nargin < 7 || isempty(extra)
        extra = struct();
    end

    Rvec = R(:);
    has_nonfinite = any(~isfinite(Rvec));
    if has_nonfinite
        residual_norm = NaN;
    else
        residual_norm = norm(Rvec, 2);
    end

    rel_scale = relative_scale_from_extra(extra, Rvec);
    if has_nonfinite || ~isfinite(rel_scale) || rel_scale <= 0
        relative_residual = NaN;
    else
        relative_residual = residual_norm / rel_scale;
    end

    mon.iterations(end + 1, 1) = iter;
    mon.residual_norms(end + 1, 1) = residual_norm;
    mon.relative_residuals(end + 1, 1) = relative_residual;
    mon.RQ_norms(end + 1, 1) = get_numeric_field(terms, 'RQ_norm');
    mon.Rv_norms(end + 1, 1) = get_numeric_field(terms, 'Rv_norm');
    mon.alpha_history(end + 1, 1) = alpha;
    mon.projection_count_history(end + 1, 1) = get_numeric_field(terms, 'projection_count');
    mon.max_projection_correction_history(end + 1, 1) = get_numeric_field(terms, 'max_projection_correction');
    mon.q_min_lambda_history(end + 1, 1) = get_numeric_field(q_adm_info, 'min_lambda');
    mon.q_max_lambda_history(end + 1, 1) = get_numeric_field(q_adm_info, 'max_lambda');
    mon.q_min_distance_to_lower_history(end + 1, 1) = get_numeric_field(q_adm_info, 'min_distance_to_lower');
    mon.q_min_distance_to_upper_history(end + 1, 1) = get_numeric_field(q_adm_info, 'min_distance_to_upper');
    mon.q_num_violations_history(end + 1, 1) = get_numeric_field(q_adm_info, 'num_violations');
    mon.div_before_projection_history(end + 1, 1) = get_numeric_field(extra, 'div_before_projection');
    mon.div_after_projection_history(end + 1, 1) = get_numeric_field(extra, 'div_after_projection');
    mon.nonfinite_residual_history(end + 1, 1) = has_nonfinite;

    if isfield(extra, 'reason') && ~isempty(extra.reason)
        mon.reason = char(extra.reason);
    end
    if isfield(extra, 'converged') && ~isempty(extra.converged)
        mon.converged = logical(extra.converged);
    end
end

function value = get_numeric_field(s, name)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        value = double(s.(name));
        if ~isscalar(value)
            value = value(1);
        end
    else
        value = NaN;
    end
end

function scale = relative_scale_from_extra(extra, Rvec)
    if isfield(extra, 'relative_scale') && ~isempty(extra.relative_scale)
        scale = double(extra.relative_scale);
    elseif isfield(extra, 'U') && ~isempty(extra.U)
        scale = max(1, norm(extra.U(:), 2));
    else
        scale = max(1, norm(Rvec, 2));
    end
end
