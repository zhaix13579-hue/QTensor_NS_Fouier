#include "be2/admissibility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace be2 {
namespace {

Mat3 normalize_Q(Mat3 Q) {
    Q = 0.5 * (Q + Q.transpose()).eval();
    Q -= Mat3::Identity() * (Q.trace() / 3.0);
    return Q;
}

std::pair<Vec3, Mat3> sorted_eigenpairs_desc(const Mat3& Q) {
    Eigen::SelfAdjointEigenSolver<Mat3> es(normalize_Q(Q));
    if (es.info() != Eigen::Success) {
        throw std::runtime_error("sorted_eigenpairs_desc: eigen decomposition failed");
    }
    Vec3 lambda = es.eigenvalues();
    Mat3 V = es.eigenvectors();
    std::array<int, 3> order = {0, 1, 2};
    std::sort(order.begin(), order.end(), [&](int lhs, int rhs) {
        return lambda(lhs) > lambda(rhs);
    });
    Vec3 sorted_lambda;
    Mat3 sorted_V;
    for (int k = 0; k < 3; ++k) {
        sorted_lambda(k) = lambda(order[k]);
        sorted_V.col(k) = V.col(order[k]);
    }
    return {sorted_lambda, sorted_V};
}

double inf_norm3(const Vec3& x) {
    return x.cwiseAbs().maxCoeff();
}

QfieldProjectionInfo summarize_projection_infos(
    const std::vector<QmatProjectionInfo>& infos,
    double epsilon) {
    QfieldProjectionInfo out;
    out.epsilon_projection = epsilon;
    if (infos.empty()) {
        return out;
    }
    double correction_sum = 0.0;
    for (const QmatProjectionInfo& info : infos) {
        if (info.projected) {
            ++out.projection_count;
        }
        out.max_correction_inf = std::max(out.max_correction_inf, info.correction_inf);
        correction_sum += info.correction_inf;
        if (info.region_id >= 1 && info.region_id <= 7) {
            ++out.region_counts[static_cast<size_t>(info.region_id - 1)];
        }
    }
    out.mean_correction_inf = correction_sum / static_cast<double>(infos.size());
    return out;
}

}  // namespace

QepsilonConstants qepsilon_constants(double epsilon) {
    if (epsilon <= 0.0 || epsilon >= 1.0 / 3.0) {
        throw std::invalid_argument("qepsilon_constants: epsilon must lie in (0, 1/3)");
    }
    QepsilonConstants c;
    c.epsilon = epsilon;
    c.L = -1.0 / 3.0 + epsilon;
    c.U = 2.0 / 3.0 - 2.0 * epsilon;
    c.Smax = 1.0 / 3.0 - epsilon;
    c.C_low = -1.0 + 3.0 * epsilon;
    c.C_high = 1.0 - 3.0 * epsilon;
    return c;
}

std::pair<Vec3, LambdaProjectionInfo> project_lambda_qepsilon(
    const Vec3& lambda_in,
    double epsilon) {
    const QepsilonConstants c = qepsilon_constants(epsilon);
    Vec3 l = lambda_in;
    l.array() -= l.mean();

    const double bar1 = l(0);
    const double bar2 = l(1);
    const double L = c.L;
    const double U = c.U;
    const double Smax = c.Smax;
    const double C_low = c.C_low;
    const double C_high = c.C_high;
    const double tol = 100.0 * std::numeric_limits<double>::epsilon() *
                       std::max(1.0, inf_norm3(l));

    double lambda1 = 0.0;
    double lambda2 = 0.0;
    int region_id = 0;

    if (bar1 >= L - tol && bar2 >= L - tol && bar1 + bar2 <= Smax + tol) {
        lambda1 = bar1;
        lambda2 = bar2;
        region_id = 1;
    } else if (C_low - tol <= 2.0 * bar1 + bar2 &&
               2.0 * bar1 + bar2 <= C_high + tol && bar2 <= L + tol) {
        lambda1 = bar1 + 0.5 * bar2 + 1.0 / 6.0 - 0.5 * epsilon;
        lambda2 = L;
        region_id = 2;
    } else if (C_low - tol <= bar1 + 2.0 * bar2 &&
               bar1 + 2.0 * bar2 <= C_high + tol && bar1 <= L + tol) {
        lambda1 = L;
        lambda2 = 0.5 * bar1 + bar2 + 1.0 / 6.0 - 0.5 * epsilon;
        region_id = 3;
    } else if (bar1 + bar2 >= Smax - tol && C_low - tol <= bar1 - bar2 &&
               bar1 - bar2 <= C_high + tol) {
        lambda1 = 0.5 * (bar1 - bar2) + 1.0 / 6.0 - 0.5 * epsilon;
        lambda2 = -0.5 * (bar1 - bar2) + 1.0 / 6.0 - 0.5 * epsilon;
        region_id = 4;
    } else if (bar1 + 2.0 * bar2 >= C_high - tol && bar1 - bar2 <= C_low + tol) {
        lambda1 = L;
        lambda2 = U;
        region_id = 5;
    } else if (bar1 + 2.0 * bar2 <= C_low + tol &&
               2.0 * bar1 + bar2 <= C_low + tol) {
        lambda1 = L;
        lambda2 = L;
        region_id = 6;
    } else if (2.0 * bar1 + bar2 >= C_high - tol &&
               bar1 - bar2 >= C_high - tol) {
        lambda1 = U;
        lambda2 = L;
        region_id = 7;
    } else {
        throw std::runtime_error("project_lambda_qepsilon: Projection2Qepsilon uncovered case");
    }

    Vec3 lambda_proj;
    lambda_proj << lambda1, lambda2, -lambda1 - lambda2;
    LambdaProjectionInfo info;
    info.correction_inf = inf_norm3(lambda_proj - l);
    info.projected = info.correction_inf > 1.0e-12;
    info.region_id = region_id;
    info.epsilon_projection = epsilon;
    return {lambda_proj, info};
}

std::pair<Mat3, QmatProjectionInfo> project_Qmat_qepsilon(
    const Mat3& Q,
    double epsilon) {
    auto [lambda, V] = sorted_eigenpairs_desc(Q);
    auto [lambda_proj, linfo] = project_lambda_qepsilon(lambda, epsilon);
    Mat3 Qproj = V * lambda_proj.asDiagonal() * V.transpose();
    Qproj = normalize_Q(Qproj);

    QmatProjectionInfo info;
    static_cast<LambdaProjectionInfo&>(info) = linfo;
    info.lambda_in = lambda;
    info.lambda_proj = lambda_proj;
    return {Qproj, info};
}

std::pair<Vec5, QfieldProjectionInfo> project_qfield_qepsilon(
    const Vec5& q,
    double epsilon) {
    auto [Qproj, info] = project_Qmat_qepsilon(q5_to_Qmat(q), epsilon);
    std::vector<QmatProjectionInfo> infos = {info};
    return {Qmat_to_q5(Qproj), summarize_projection_infos(infos, epsilon)};
}

std::pair<Field, QfieldProjectionInfo> project_qfield_qepsilon(
    const Field& qfield,
    double epsilon) {
    if (qfield.components != 5) {
        throw std::invalid_argument("project_qfield_qepsilon: qfield must have 5 components");
    }
    Field out = make_qfield(qfield.ny, qfield.nx);
    std::vector<QmatProjectionInfo> infos;
    infos.reserve(static_cast<size_t>(qfield.points()));
    for (int point = 0; point < qfield.points(); ++point) {
        auto [Qproj, info] = project_Qmat_qepsilon(qfield_point_to_Qmat(qfield, point), epsilon);
        set_qfield_point_from_q5(out, point, Qmat_to_q5(Qproj));
        infos.push_back(info);
    }
    return {out, summarize_projection_infos(infos, epsilon)};
}

QfieldAdmissibilityInfo qfield_admissibility_diagnostics(
    const Field& q,
    double margin) {
    if (q.components != 5) {
        throw std::invalid_argument("qfield_admissibility_diagnostics: q must have 5 components");
    }
    QfieldAdmissibilityInfo info;
    info.margin = margin;
    const double lower = -1.0 / 3.0;
    const double upper = 2.0 / 3.0;
    for (int point = 0; point < q.points(); ++point) {
        auto [lambda, V] = sorted_eigenpairs_desc(qfield_point_to_Qmat(q, point));
        (void)V;
        const double point_min = lambda.minCoeff();
        const double point_max = lambda.maxCoeff();
        info.min_lambda = std::min(info.min_lambda, point_min);
        info.max_lambda = std::max(info.max_lambda, point_max);
        const double lower_dist = (lambda.array() - lower).minCoeff();
        const double upper_dist = (upper - lambda.array()).minCoeff();
        info.min_distance_to_lower = std::min(info.min_distance_to_lower, lower_dist);
        info.min_distance_to_upper = std::min(info.min_distance_to_upper, upper_dist);
        if (lower_dist <= margin || upper_dist <= margin) {
            ++info.num_violations;
        }
    }
    info.ok = info.num_violations == 0;
    return info;
}

bool is_qfield_admissible(const Field& q, double margin) {
    return qfield_admissibility_diagnostics(q, margin).ok;
}

}  // namespace be2

