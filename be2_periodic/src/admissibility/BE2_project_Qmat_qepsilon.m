function [Qproj, info] = BE2_project_Qmat_qepsilon(Q, epsilon)
%BE2_PROJECT_QMAT_QEPSILON Project a 3-by-3 Q tensor onto Q_epsilon.
    if nargin < 2 || isempty(epsilon)
        epsilon = 1.0e-5;
    end
    if ~isequal(size(Q), [3, 3])
        error('BE2_project_Qmat_qepsilon:InvalidQ', 'Q must be 3-by-3.');
    end

    Qwork = 0.5 * (Q + Q.');
    Qwork = Qwork - trace(Qwork)/3 * eye(3);

    [V, D] = eig(Qwork);
    [lambda, order] = sort(diag(D), 'descend');
    V = V(:, order);
    [lambda_proj, linfo] = BE2_project_lambda_qepsilon(lambda, epsilon);

    Qproj = V * diag(lambda_proj) * V.';
    Qproj = 0.5 * (Qproj + Qproj.');
    Qproj = Qproj - trace(Qproj)/3 * eye(3);

    info = linfo;
    info.lambda_in = lambda(:);
    info.lambda_proj = lambda_proj(:);
end

