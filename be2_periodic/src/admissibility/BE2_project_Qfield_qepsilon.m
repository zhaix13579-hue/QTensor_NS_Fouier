function [qproj, proj_info] = BE2_project_Qfield_qepsilon(qfield, epsilon)
%BE2_PROJECT_QFIELD_QEPSILON Pointwise Q_epsilon projection for q fields.
    if nargin < 2 || isempty(epsilon)
        epsilon = 1.0e-5;
    end

    if isvector(qfield)
        if numel(qfield) ~= 5
            error('BE2_project_Qfield_qepsilon:InvalidVector', ...
                'qfield vector must have length 5.');
        end
        [Qproj, info] = BE2_project_Qmat_qepsilon(BE2_q5_to_Qmat(qfield), epsilon);
        qproj = BE2_Qmat_to_q5(Qproj);
        proj_info = summarize_info(info, epsilon, 1);
        return;
    end

    sz = size(qfield);
    if sz(end) ~= 5
        error('BE2_project_Qfield_qepsilon:InvalidField', ...
            'last dimension of qfield must have length 5.');
    end

    qvals = reshape(qfield, [], 5);
    qproj_vals = zeros(size(qvals));
    infos(numel(qvals(:, 1))) = struct('projected', false, 'region_id', 0, ...
        'correction_inf', 0, 'epsilon_projection', epsilon, ...
        'lambda_in', zeros(3, 1), 'lambda_proj', zeros(3, 1));

    for k = 1:size(qvals, 1)
        Q = BE2_q5_to_Qmat(qvals(k, :).');
        [Qp, infos(k)] = BE2_project_Qmat_qepsilon(Q, epsilon);
        qproj_vals(k, :) = BE2_Qmat_to_q5(Qp).';
    end

    qproj = reshape(qproj_vals, sz);
    proj_info = summarize_info(infos, epsilon, size(qvals, 1));
end

function proj_info = summarize_info(infos, epsilon, npoints)
    corrections = zeros(npoints, 1);
    projected = false(npoints, 1);
    region_counts = zeros(1, 7);
    for k = 1:npoints
        corrections(k) = infos(k).correction_inf;
        projected(k) = infos(k).projected;
        rid = infos(k).region_id;
        if rid >= 1 && rid <= 7
            region_counts(rid) = region_counts(rid) + 1;
        end
    end

    proj_info = struct();
    proj_info.projection_count = sum(projected);
    proj_info.max_correction_inf = max(corrections);
    proj_info.mean_correction_inf = mean(corrections);
    proj_info.region_counts = region_counts;
    proj_info.epsilon_projection = epsilon;
end

