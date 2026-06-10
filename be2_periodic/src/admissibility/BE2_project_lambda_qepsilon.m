function [lambda_proj, info] = BE2_project_lambda_qepsilon(lambda_in, epsilon)
%BE2_PROJECT_LAMBDA_QEPSILON Project eigenvalues onto Q_epsilon.
    if nargin < 2 || isempty(epsilon)
        epsilon = 1.0e-5;
    end
    c = BE2_qepsilon_constants(epsilon);

    l = lambda_in(:);
    if numel(l) ~= 3
        error('BE2_project_lambda_qepsilon:InvalidLambda', ...
            'lambda_in must have three entries.');
    end
    l = l - mean(l);

    bar1 = l(1);
    bar2 = l(2);
    L = c.L;
    U = c.U;
    Smax = c.Smax;
    C_low = c.C_low;
    C_high = c.C_high;
    tol = 100 * eps * max(1, norm(l, inf));

    if bar1 >= L-tol && bar2 >= L-tol && bar1+bar2 <= Smax+tol
        lambda1 = bar1;
        lambda2 = bar2;
        region_id = 1;

    elseif C_low-tol <= 2*bar1+bar2 && 2*bar1+bar2 <= C_high+tol && bar2 <= L+tol
        lambda1 = bar1 + 0.5*bar2 + 1/6 - 0.5*epsilon;
        lambda2 = L;
        region_id = 2;

    elseif C_low-tol <= bar1+2*bar2 && bar1+2*bar2 <= C_high+tol && bar1 <= L+tol
        lambda1 = L;
        lambda2 = 0.5*bar1 + bar2 + 1/6 - 0.5*epsilon;
        region_id = 3;

    elseif bar1+bar2 >= Smax-tol && C_low-tol <= bar1-bar2 && bar1-bar2 <= C_high+tol
        lambda1 = 0.5*(bar1-bar2) + 1/6 - 0.5*epsilon;
        lambda2 = -0.5*(bar1-bar2) + 1/6 - 0.5*epsilon;
        region_id = 4;

    elseif bar1+2*bar2 >= C_high-tol && bar1-bar2 <= C_low+tol
        lambda1 = L;
        lambda2 = U;
        region_id = 5;

    elseif bar1+2*bar2 <= C_low+tol && 2*bar1+bar2 <= C_low+tol
        lambda1 = L;
        lambda2 = L;
        region_id = 6;

    elseif 2*bar1+bar2 >= C_high-tol && bar1-bar2 >= C_high-tol
        lambda1 = U;
        lambda2 = L;
        region_id = 7;

    else
        error('BE2_project_lambda_qepsilon:UncoveredCase', ...
            'Projection2Qepsilon uncovered case.');
    end

    lambda_proj = [lambda1; lambda2; -lambda1-lambda2];
    correction_inf = norm(lambda_proj - l, inf);

    info = struct();
    info.projected = correction_inf > 1.0e-12;
    info.region_id = region_id;
    info.correction_inf = correction_inf;
    info.epsilon_projection = epsilon;
end

