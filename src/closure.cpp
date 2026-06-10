#include "be2/closure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace be2 {
namespace {

bool is_admissible(const std::function<bool(double)>& mark, double a) {
    try {
        return mark(a);
    } catch (...) {
        return false;
    }
}

std::pair<double, bool> safe_phi(const std::function<double(double)>& phi, double a) {
    try {
        const double value = phi(a);
        return {value, std::isfinite(value)};
    } catch (...) {
        return {std::numeric_limits<double>::infinity(), false};
    }
}

std::pair<double, bool> safe_dif(const std::function<double(double)>& dif, double a) {
    try {
        const double value = dif(a);
        return {value, std::isfinite(value)};
    } catch (...) {
        return {std::numeric_limits<double>::infinity(), false};
    }
}

bool wolfe_ok(double a,
              double rho,
              double sigma,
              double phia,
              double phi0,
              double difa,
              double dif0,
              const std::function<bool(double)>& mark,
              double a0) {
    return std::isfinite(phia) && std::isfinite(phi0) && std::isfinite(difa) &&
           std::isfinite(dif0) && is_admissible(mark, a) &&
           phia - phi0 <= rho * (a - a0) * dif0 && difa >= sigma * dif0;
}

int choose_case(double a0,
                double a1,
                double a2,
                double phi0,
                double phi1,
                double phi2,
                double dif0,
                double dif2) {
    if (a0 < a1 && a1 < a2 && phi0 > phi1 && phi2 > phi1) {
        return 1;
    }
    if (a0 < a2 && phi0 < phi2 && dif0 < 0) {
        return 2;
    }
    if (a0 < a2 && phi0 > phi2 && dif0 < 0 && dif2 > 0) {
        return 3;
    }
    if (a0 < a2 && phi0 > phi2 && dif0 < 0 && dif2 < 0) {
        return 4;
    }
    return -1;
}

std::pair<double, bool> cubic_stationary_point(
    const Eigen::Matrix<double, 4, 4>& A,
    const Eigen::Matrix<double, 4, 1>& rhs) {
    Eigen::FullPivLU<Eigen::Matrix<double, 4, 4>> lu(A);
    if (!lu.isInvertible()) {
        return {std::numeric_limits<double>::quiet_NaN(), false};
    }
    const Eigen::Matrix<double, 4, 1> vec_par = lu.solve(rhs);
    const double aa = vec_par(0);
    const double bb = vec_par(1);
    const double cc = vec_par(2);
    const double disc = bb * bb - 3.0 * aa * cc;
    if (!(std::isfinite(aa) && std::isfinite(bb) && std::isfinite(cc)) ||
        aa == 0.0 || disc < 0.0) {
        return {std::numeric_limits<double>::quiet_NaN(), false};
    }
    const double alpha = (-bb + std::sqrt(disc)) / (3.0 * aa);
    return {alpha, std::isfinite(alpha)};
}

std::pair<double, bool> interp_three_points(double alpha_0,
                                            double alpha_1,
                                            double alpha_2,
                                            double varphi_0,
                                            double varphi_1,
                                            double varphi_2,
                                            double diff_0,
                                            double diff_1,
                                            int tab) {
    Eigen::Matrix<double, 4, 4> A;
    Eigen::Matrix<double, 4, 1> rhs;
    if (tab == 0) {
        A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
             std::pow(alpha_1, 3), std::pow(alpha_1, 2), alpha_1, 1.0,
             std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
             3.0 * alpha_0 * alpha_0, 2.0 * alpha_0, 1.0, 0.0;
        rhs << varphi_0, varphi_1, varphi_2, diff_0;
    } else {
        A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
             std::pow(alpha_1, 3), std::pow(alpha_1, 2), alpha_1, 1.0,
             std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
             3.0 * alpha_1 * alpha_1, 2.0 * alpha_1, 1.0, 0.0;
        rhs << varphi_0, varphi_1, varphi_2, diff_1;
    }
    return cubic_stationary_point(A, rhs);
}

std::pair<double, bool> interp_two_points(double alpha_0,
                                          double alpha_2,
                                          double varphi_0,
                                          double varphi_2,
                                          double diff_0,
                                          double diff_2) {
    Eigen::Matrix<double, 4, 4> A;
    A << std::pow(alpha_0, 3), std::pow(alpha_0, 2), alpha_0, 1.0,
         std::pow(alpha_2, 3), std::pow(alpha_2, 2), alpha_2, 1.0,
         3.0 * alpha_0 * alpha_0, 2.0 * alpha_0, 1.0, 0.0,
         3.0 * alpha_2 * alpha_2, 2.0 * alpha_2, 1.0, 0.0;
    Eigen::Matrix<double, 4, 1> rhs;
    rhs << varphi_0, varphi_2, diff_0, diff_2;
    return cubic_stationary_point(A, rhs);
}

double midpoint_admissible(double lo, double hi, const std::function<bool(double)>& mark) {
    double alpha = 0.5 * (lo + hi);
    for (int k = 0; k < 40; ++k) {
        if (alpha > 0.0 && is_admissible(mark, alpha)) {
            return alpha;
        }
        hi = alpha;
        alpha = 0.5 * (lo + hi);
    }
    return 0.0;
}

double protect_candidate(double alpha,
                         double lo,
                         double hi,
                         const std::function<bool(double)>& mark) {
    if (!(std::isfinite(alpha) && alpha > lo && alpha < hi && is_admissible(mark, alpha))) {
        return midpoint_admissible(lo, hi, mark);
    }
    return alpha;
}

struct LineEval {
    double phi = std::numeric_limits<double>::infinity();
    double dif = std::numeric_limits<double>::infinity();
    bool ok = false;
};

LineEval evaluate_line(const std::function<double(double)>& phi,
                       const std::function<double(double)>& dif,
                       const std::function<bool(double)>& mark,
                       double a) {
    LineEval out;
    out.ok = std::isfinite(a) && a > 0.0 && is_admissible(mark, a);
    if (!out.ok) {
        return out;
    }
    const auto [phia, pok] = safe_phi(phi, a);
    const auto [difa, dok] = safe_dif(dif, a);
    out.phi = phia;
    out.dif = difa;
    out.ok = pok && dok;
    return out;
}

Mat3 normalize_Q(Mat3 Q) {
    Q = 0.5 * (Q + Q.transpose()).eval();
    Q -= Mat3::Identity() * (Q.trace() / 3.0);
    return Q;
}

}  // namespace

ClosureBasis closure_basis_matrices() {
    ClosureBasis b;
    b.X1 = Mat5::Zero();
    b.X1.diagonal() << -9.0, -3.0, -12.0, -12.0, -12.0;

    b.X2 = Mat5::Zero();
    b.X2.diagonal() << -3.0 / 2.0, 1.0 / 2.0, -1.0, -1.0, 2.0;

    b.X3 = Mat5::Zero();
    b.X3(0, 1) = 3.0 / 2.0;
    b.X3(1, 0) = 3.0 / 2.0;
    b.X3(2, 2) = -3.0;
    b.X3(3, 3) = 3.0;

    b.X4 = Mat5::Zero();
    b.X4.diagonal() << 18.0 / 35.0, 1.0 / 35.0, -16.0 / 35.0,
        -16.0 / 35.0, 4.0 / 35.0;

    b.X5 = Mat5::Zero();
    b.X5(0, 0) = 27.0 / 140.0;
    b.X5(0, 1) = -3.0 / 28.0;
    b.X5(1, 0) = -3.0 / 28.0;
    b.X5(1, 1) = 19.0 / 140.0;
    b.X5(2, 2) = -16.0 / 35.0;
    b.X5(3, 3) = 4.0 / 35.0;
    b.X5(4, 4) = -16.0 / 35.0;

    b.X6 = Mat5::Zero();
    b.X6(0, 0) = -9.0 / 35.0;
    b.X6(0, 1) = 3.0 / 28.0;
    b.X6(1, 0) = 3.0 / 28.0;
    b.X6(1, 1) = -1.0 / 70.0;
    b.X6(2, 2) = 18.0 / 35.0;
    b.X6(3, 3) = -2.0 / 35.0;
    b.X6(4, 4) = -2.0 / 35.0;
    return b;
}

Mat3 q5_to_Qmat(const Vec5& q) {
    Mat3 Q;
    Q << 2.0 / 3.0 * q(0), 0.5 * q(2), 0.5 * q(3),
         0.5 * q(2), q(1) - 1.0 / 3.0 * q(0), 0.5 * q(4),
         0.5 * q(3), 0.5 * q(4), -q(1) - 1.0 / 3.0 * q(0);
    return Q;
}

Vec5 Qmat_to_q5(const Mat3& Q) {
    Vec5 q;
    const double q1 = 1.5 * Q(0, 0);
    q << q1,
         Q(1, 1) + (1.0 / 3.0) * q1,
         2.0 * Q(0, 1),
         2.0 * Q(0, 2),
         2.0 * Q(1, 2);
    return q;
}

QuasiEntropyResult quasi_entropy4(const Vec3& a, double s, double bval) {
    const double a1 = a(0);
    const double a2 = a(1);
    const double a3 = a(2);
    Eigen::Matrix<double, 1, 3> W1;
    W1 << 1.0 / 3.0 * (2.0 * s + 1.0),
        1.0 / 3.0 * (1.0 - s + 3.0 * bval),
        1.0 / 3.0 * (1.0 - s - 3.0 * bval);
    Eigen::Matrix<double, 1, 3> W2;
    W2 << 1.0 / 3.0 * (1.0 - s),
        1.0 / 6.0 * (2.0 + s - 3.0 * bval),
        1.0 / 6.0 * (2.0 + s + 3.0 * bval);
    Eigen::Matrix<double, 1, 3> T;
    T << -bval, 0.5 * (s + bval), 0.5 * (bval - s);

    const ClosureBasis X = closure_basis_matrices();
    const Mat5 PR = a1 * X.X4 + a2 * X.X5 + a3 * X.X6;
    const Mat5 R1 = -1.0 / 45.0 * X.X1 - 4.0 / 21.0 * (s * X.X2 + bval * X.X3) + PR;
    const Mat5 R3 = -1.0 / 15.0 * X.X1 + 4.0 / 7.0 * (s * X.X2 + bval * X.X3) +
                    0.5 * PR;
    const Mat5 R4 = -1.0 / 60.0 * X.X1 - 1.0 / 14.0 * (s * X.X2 + bval * X.X3) -
                    0.5 * PR;

    const double Block_R22 = R1(1, 1) - bval * bval;
    const double Block_R12 = R1(0, 1) - s * bval;
    const double Block_1 = R1(0, 0) - s * s;
    const double Block_2 =
        (R1(0, 0) - s * s) * (R1(1, 1) - bval * bval) -
        (R1(0, 1) - s * bval) * (R1(0, 1) - s * bval);
    const double Block_3 = R3(0, 0) * R3(1, 1) - R3(0, 1) * R3(0, 1);
    const double Block_4 = W2(0) * R4(4, 4) - T(0) * T(0);
    const double Block_5 = W2(2) * R4(2, 2) - T(2) * T(2);
    const double Block_6 = R4(0, 0) * R4(1, 1) - R4(0, 1) * R4(0, 1);
    const double Block_7 = W2(1) * R4(3, 3) - T(1) * T(1);

    const double checks[] = {
        Block_1, Block_2, R1(2, 2), R1(3, 3), R1(4, 4), R3(0, 0), Block_3,
        R3(2, 2), R3(3, 3), R3(4, 4), W1(0), W1(1), W1(2), W2(0), Block_4,
        W2(2), Block_5, W2(1), Block_6, Block_7};
    for (double v : checks) {
        if (!(v > 0.0)) {
            return QuasiEntropyResult{};
        }
    }

    QuasiEntropyResult out;
    out.positive_definite = true;

    const double DP_1 = 1.0 / Block_2;
    const double DP_2 = 1.0 / Block_3;
    const double DP_3 = 1.0 / Block_6;
    const double DP_4 = 1.0 / R1(2, 2) + 1.0 / R3(2, 2);
    const double DP_5 = 1.0 / R1(3, 3) + 1.0 / R3(3, 3);
    const double DP_6 = 1.0 / R1(4, 4) + 1.0 / R3(4, 4);
    const double DP_7 = W2(0) / Block_4;
    const double DP_8 = W2(1) / Block_7;
    const double DP_9 = W2(2) / Block_5;

    out.xi = -std::log(Block_2) - 2.0 * std::log(Block_3) - 2.0 * std::log(Block_6) -
             (std::log(R1(2, 2)) + std::log(R1(3, 3)) + std::log(R1(4, 4)) +
              2.0 * (std::log(R3(2, 2)) + std::log(R3(3, 3)) + std::log(R3(4, 4)))) -
             2.0 * std::log(Block_4) - 2.0 * std::log(Block_7) -
             2.0 * std::log(Block_5) - std::log(W1(0)) - std::log(W1(1)) -
             std::log(W1(2)) + 10.0 * std::log(6.0) + std::log(1024.0);

    out.grad(0) =
        -DP_1 * (18.0 / 35.0 * Block_R22 + 1.0 / 35.0 * Block_1) -
        2.0 * DP_2 * (1.0 / 70.0 * R3(0, 0) + 9.0 / 35.0 * R3(1, 1)) +
        2.0 * DP_3 * (1.0 / 70.0 * R4(0, 0) + 9.0 / 35.0 * R4(1, 1)) +
        16.0 / 35.0 * (DP_4 + DP_5) - 4.0 / 35.0 * DP_6 + 4.0 / 35.0 * DP_7 -
        16.0 / 35.0 * DP_8 - 16.0 / 35.0 * DP_9;

    out.grad(1) =
        -DP_1 * (27.0 / 140.0 * Block_R22 + 19.0 / 140.0 * Block_1 +
                 3.0 / 14.0 * Block_R12) -
        2.0 * DP_2 *
            (19.0 / 280.0 * R3(0, 0) + 27.0 / 280.0 * R3(1, 1) +
             3.0 / 28.0 * R3(0, 1)) +
        2.0 * DP_3 *
            (19.0 / 280.0 * R4(0, 0) + 27.0 / 280.0 * R4(1, 1) +
             3.0 / 28.0 * R4(0, 1)) +
        16.0 / 35.0 * (DP_4 + DP_6) - 4.0 / 35.0 * DP_5 -
        16.0 / 35.0 * DP_7 + 4.0 / 35.0 * DP_8 - 16.0 / 35.0 * DP_9;

    out.grad(2) =
        DP_1 * (9.0 / 35.0 * Block_R22 + 1.0 / 70.0 * Block_1 +
                3.0 / 14.0 * Block_R12) +
        2.0 * DP_2 *
            (1.0 / 140.0 * R3(0, 0) + 9.0 / 70.0 * R3(1, 1) +
             3.0 / 28.0 * R3(0, 1)) -
        2.0 * DP_3 *
            (1.0 / 140.0 * R4(0, 0) + 9.0 / 70.0 * R4(1, 1) +
             3.0 / 28.0 * R4(0, 1)) +
        2.0 / 35.0 * (DP_5 + DP_6) - 18.0 / 35.0 * DP_4 -
        2.0 / 35.0 * DP_7 - 2.0 / 35.0 * DP_8 + 18.0 / 35.0 * DP_9;
    return out;
}

std::pair<double, LineSearchInfo> closure_line_search_wolfe(
    const std::function<double(double)>& phi,
    const std::function<double(double)>& dif,
    const std::function<bool(double)>& mark,
    const ClosureBfgsOptions& opts) {
    const double rho = opts.wolfe_rho;
    const double sigma = opts.wolfe_sigma;
    double a0 = 0.0;
    double a2 = opts.initial_alpha_upper;
    LineSearchInfo info;

    if (!is_admissible(mark, a0)) {
        info.failure = true;
        info.reason = "initial_alpha_not_admissible";
        return {0.0, info};
    }

    while (!is_admissible(mark, a2)) {
        ++info.domain_halving_count;
        if (a2 < opts.min_domain_alpha) {
            info.failure = true;
            info.reason = "no_positive_admissible_initial_bracket";
            return {0.0, info};
        }
        a2 /= 2.0;
    }

    double a1 = 0.5 * (a0 + a2);
    double alpha = a1;

    auto [phi0, ok0] = safe_phi(phi, a0);
    auto [phi1, ok1] = safe_phi(phi, a1);
    auto [phi2, ok2] = safe_phi(phi, a2);
    auto [dif0, dok0] = safe_dif(dif, a0);
    auto [dif1, dok1] = safe_dif(dif, a1);
    auto [dif2, dok2] = safe_dif(dif, a2);
    info.phi0 = phi0;
    info.dif0 = dif0;

    if (!(ok0 && ok1 && ok2 && dok0 && dok1 && dok2)) {
        info.failure = true;
        info.reason = "nonfinite_initial_line_search_value";
        return {0.0, info};
    }
    if (dif0 >= 0.0) {
        info.failure = true;
        info.reason = "initial_direction_not_descent";
        return {0.0, info};
    }

    if (wolfe_ok(a1, rho, sigma, phi1, phi0, dif1, dif0, mark, a0)) {
        info.reason = "initial_midpoint_satisfies_wolfe";
        info.wolfe_satisfied = true;
        return {a1, info};
    }

    int flag = choose_case(a0, a1, a2, phi0, phi1, phi2, dif0, dif2);
    if (flag == -1) {
        flag = 1;
        ++info.protective_fallback_count;
    }

    for (int num = 0; num < opts.line_search_max_iter; ++num) {
        const auto [difa_current, dok_current] = safe_dif(dif, alpha);
        if (dok_current && std::abs(difa_current) <= opts.line_search_derivative_tol) {
            break;
        }

        if (flag == 0) {
            break;
        }

        if (flag == 1) {
            auto [candidate, interp_ok] =
                interp_three_points(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 0);
            ++info.three_point_cubic_count;
            if (!interp_ok || std::abs(candidate - a1) < opts.interpolation_stall_tol) {
                auto second = interp_three_points(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 1);
                candidate = second.first;
                interp_ok = second.second;
                ++info.three_point_cubic_count;
            }
            const double protected_candidate = protect_candidate(candidate, a0, a2, mark);
            if (!interp_ok) {
                ++info.protective_fallback_count;
            }
            LineEval eval = evaluate_line(phi, dif, mark, protected_candidate);
            double alpha_candidate = protected_candidate;
            if (!eval.ok) {
                alpha_candidate = midpoint_admissible(a0, a2, mark);
                eval = evaluate_line(phi, dif, mark, alpha_candidate);
                ++info.protective_fallback_count;
            }
            if (!eval.ok) {
                info.failure = true;
                info.reason = "case1_no_finite_admissible_candidate";
                return {0.0, info};
            }
            alpha = alpha_candidate;
            if (wolfe_ok(alpha, rho, sigma, eval.phi, phi0, eval.dif, dif0, mark, a0)) {
                flag = 0;
            } else if (alpha < a1) {
                if (eval.phi > phi1) {
                    a0 = alpha;
                    phi0 = eval.phi;
                    dif0 = eval.dif;
                } else {
                    a2 = a1;
                    phi2 = phi1;
                    dif2 = dif1;
                    a1 = alpha;
                    phi1 = eval.phi;
                    dif1 = eval.dif;
                }
            } else {
                if (eval.phi > phi1) {
                    a2 = alpha;
                    phi2 = eval.phi;
                    dif2 = eval.dif;
                } else {
                    a0 = a1;
                    phi0 = phi1;
                    dif0 = dif1;
                    a1 = alpha;
                    phi1 = eval.phi;
                    dif1 = eval.dif;
                }
            }
        } else if (flag == 2 || flag == 3) {
            auto [candidate, interp_ok] = interp_two_points(a0, a2, phi0, phi2, dif0, dif2);
            ++info.two_point_cubic_count;
            double alpha_candidate = protect_candidate(candidate, a0, a2, mark);
            if (!interp_ok) {
                ++info.protective_fallback_count;
            }
            LineEval eval = evaluate_line(phi, dif, mark, alpha_candidate);
            if (!eval.ok) {
                alpha_candidate = midpoint_admissible(a0, a2, mark);
                eval = evaluate_line(phi, dif, mark, alpha_candidate);
                ++info.protective_fallback_count;
            }
            if (!eval.ok) {
                info.failure = true;
                info.reason = "case23_no_finite_admissible_candidate";
                return {0.0, info};
            }
            a1 = alpha_candidate;
            alpha = a1;
            phi1 = eval.phi;
            dif1 = eval.dif;
            if (wolfe_ok(a1, rho, sigma, phi1, phi0, dif1, dif0, mark, a0)) {
                flag = 0;
            } else if (phi1 < phi0 && phi1 < phi2) {
                flag = 1;
            } else if (flag == 3 && dif1 > 0.0) {
                a2 = a1;
                phi2 = phi1;
                dif2 = dif1;
                flag = 3;
            } else if (flag == 3) {
                a0 = a1;
                phi0 = phi1;
                dif0 = dif1;
                flag = 2;
            } else {
                flag = 2;
            }
        } else if (flag == 4) {
            a1 = a2;
            phi1 = phi2;
            dif1 = dif2;
            a2 *= 2.0;
            while (!is_admissible(mark, a2)) {
                a2 = 0.5 * (a1 + a2);
                ++info.domain_halving_count;
                if (std::abs(a2 - a1) < opts.min_domain_alpha) {
                    alpha = a1;
                    break;
                }
            }
            LineEval eval = evaluate_line(phi, dif, mark, a2);
            if (!eval.ok) {
                info.failure = true;
                info.reason = "case4_no_finite_admissible_candidate";
                return {0.0, info};
            }
            phi2 = eval.phi;
            dif2 = eval.dif;
            alpha = a2;
            if (wolfe_ok(a2, rho, sigma, phi2, phi0, dif2, dif0, mark, a0)) {
                flag = 0;
            } else if (phi1 < phi2 && phi1 < phi0) {
                flag = 1;
            } else if (dif2 > 0.0) {
                flag = 2;
            } else {
                flag = 4;
            }
        }

        info.iterations = num + 1;
        if (flag == 0) {
            info.wolfe_satisfied = true;
            info.reason = "wolfe_satisfied";
            return {alpha, info};
        }
    }

    const double phia = phi(alpha);
    const double difa = dif(alpha);
    if (wolfe_ok(alpha, rho, sigma, phia, phi0, difa, dif0, mark, a0)) {
        info.wolfe_satisfied = true;
        info.reason = "wolfe_satisfied_at_exit";
    } else {
        const LineEval eval = evaluate_line(phi, dif, mark, alpha);
        if (eval.ok && alpha > 0.0) {
            info.final_alpha = alpha;
            info.reason = "line_search_iteration_limit_reference_return";
            return {alpha, info};
        }
        info.failure = true;
        info.reason = "line_search_iteration_limit";
        alpha = 0.0;
    }
    return {alpha, info};
}

std::pair<Vec3, BfgsInfo> closure_bfgs_linesearch_solver(
    const Vec3& a0,
    double s,
    double b,
    const ClosureBfgsOptions& opts) {
    Vec3 a = a0;
    Mat3 Hessian = opts.initial_inverse_hessian;
    Hessian = 0.5 * (Hessian + Hessian.transpose()).eval();

    BfgsInfo info;
    info.max_iteration = opts.max_iteration;
    info.tol = opts.tol;
    info.a0 = a0;

    QuasiEntropyResult qe = quasi_entropy4(a, s, b);
    info.objective_initial = qe.xi;
    info.initial_valid = qe.positive_definite && qe.grad.allFinite() && std::isfinite(qe.xi);
    if (!info.initial_valid) {
        info.reason = "initial_point_invalid";
        info.status = "failed";
        info.line_search_failure = false;
        return {a, info};
    }
    Vec3 grad_qe = qe.grad;
    info.grad_norm_initial = grad_qe.norm();
    info.grad_norm_final = info.grad_norm_initial;

    int k = 0;
    while (info.grad_norm_final > opts.tol && k < opts.max_iteration) {
        Vec3 dir = -Hessian * grad_qe;
        if (!dir.allFinite() ||
            grad_qe.dot(dir) >= -opts.descent_tol * std::max(1.0, grad_qe.norm() * dir.norm())) {
            Hessian = Mat3::Identity();
            dir = -grad_qe;
            ++info.invalid_direction_count;
        }
        if (grad_qe.dot(dir) >= 0.0 || !dir.allFinite()) {
            info.reason = "direction_not_descent_after_reset";
            info.status = "failed";
            break;
        }

        auto phi = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).xi;
        };
        auto phi_diff = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).grad.dot(dir);
        };
        auto mark = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).positive_definite;
        };
        auto [alpha, ls_info] = closure_line_search_wolfe(phi, phi_diff, mark, opts);
        info.line_search_iterations += ls_info.iterations;
        info.line_search_info.push_back(ls_info);
        if (ls_info.failure || alpha <= 0.0 || !std::isfinite(alpha)) {
            info.line_search_failure = true;
            info.reason = "line_search_failure:" + ls_info.reason;
            info.status = "failed";
            break;
        }

        const Vec3 s_dir = alpha * dir;
        const Vec3 a_new = a + s_dir;
        QuasiEntropyResult qe_new = quasi_entropy4(a_new, s, b);
        if (!qe_new.positive_definite || !std::isfinite(qe_new.xi) || !qe_new.grad.allFinite()) {
            info.reason = "accepted_point_invalid";
            info.status = "failed";
            break;
        }
        const Vec3 grad_new = qe_new.grad;
        const Vec3 y = grad_new - grad_qe;
        const double ys = y.dot(s_dir);
        if (y.norm() < opts.reset_y_norm_tol || ys <= opts.reset_ys_tol) {
            Hessian = Mat3::Identity();
            ++info.reset_count;
        } else {
            Hessian = Hessian +
                      (1.0 + (y.transpose() * Hessian * y)(0, 0) / ys) *
                          (s_dir * s_dir.transpose()) / ys -
                      (s_dir * y.transpose() * Hessian + Hessian * y * s_dir.transpose()) / ys;
            Hessian = 0.5 * (Hessian + Hessian.transpose()).eval();
        }

        a = a_new;
        qe = qe_new;
        grad_qe = grad_new;
        ++k;
        info.accepted_alpha_history.push_back(alpha);
        info.grad_norm_history.push_back(grad_qe.norm());
        info.objective_history.push_back(qe.xi);
        info.grad_norm_final = grad_qe.norm();
        info.objective_final = qe.xi;
    }

    info.iter = k;
    QuasiEntropyResult final_qe = quasi_entropy4(a, s, b);
    info.final_valid =
        final_qe.positive_definite && std::isfinite(final_qe.xi) && final_qe.grad.allFinite();
    if (info.final_valid) {
        info.grad_norm_final = final_qe.grad.norm();
        info.objective_final = final_qe.xi;
    }
    if (info.status != "failed") {
        if (info.final_valid && info.grad_norm_final <= opts.tol) {
            info.status = "converged";
            info.reason = "gradient_tolerance_met";
        } else {
            info.status = "failed";
            info.reason = "max_iteration_reached";
        }
    }
    info.success = info.status == "converged";
    return {a, info};
}

double legacy_line_search_reference(
    const std::function<double(double)>& phi,
    const std::function<double(double)>& dif,
    const std::function<bool(double)>& mark) {
    const double rho = 0.05;
    const double sigma = 0.9;
    double a0 = 0.0;
    double a2 = 2.0;

    while (!mark(a2)) {
        if (a2 < 1.0e-6) {
            return 0.5 * (a0 + a2);
        }
        a2 /= 2.0;
    }

    double a1 = 0.5 * (a0 + a2);
    double a = a1;
    double phi0 = phi(a0);
    double phi1 = phi(a1);
    double phi2 = phi(a2);
    double dif0 = dif(a0);
    double dif1 = dif(a1);
    double dif2 = dif(a2);

    auto legacy_wolfe = [](double alpha,
                           double rho_local,
                           double sigma_local,
                           double phia,
                           double phi0_local,
                           double difa,
                           double dif0_local,
                           double a0_local) {
        return phia - phi0_local <= rho_local * (alpha - a0_local) * dif0_local &&
               difa >= sigma_local * dif0_local;
    };

    if (legacy_wolfe(a1, rho, sigma, phi1, phi0, dif1, dif0, a0)) {
        return a1;
    }

    int flag = choose_case(a0, a1, a2, phi0, phi1, phi2, dif0, dif2);
    if (flag < 0) {
        throw std::runtime_error("legacy_line_search_reference: unclassified initial bracket");
    }

    int num = 0;
    while (num < 100 && std::abs(dif(a)) > 1.0e-12) {
        switch (flag) {
            case 0:
                break;
            case 1: {
                constexpr double epsilon = 1.0e-3;
                auto interp = interp_three_points(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 0);
                a = interp.first;
                if (std::abs(a - a1) < epsilon) {
                    a = interp_three_points(a0, a1, a2, phi0, phi1, phi2, dif0, dif1, 1).first;
                }
                const double phia = phi(a);
                const double difa = dif(a);
                if (legacy_wolfe(a, rho, sigma, phia, phi0, difa, dif0, a0)) {
                    flag = 0;
                } else {
                    flag = 1;
                    if (a < a1) {
                        if (phia > phi1) {
                            a0 = a;
                            phi0 = phia;
                            dif0 = difa;
                        } else {
                            a2 = a1;
                            phi2 = phi1;
                            dif2 = dif1;
                            a1 = a;
                            phi1 = phia;
                            dif1 = difa;
                        }
                    } else {
                        if (phia > phi1) {
                            a2 = a;
                            phi2 = phia;
                            dif2 = difa;
                        } else {
                            a0 = a1;
                            phi0 = phi1;
                            dif0 = dif1;
                            a1 = a;
                            phi1 = phia;
                            dif1 = difa;
                        }
                    }
                }
                break;
            }
            case 2: {
                a1 = interp_two_points(a0, a2, phi0, phi2, dif0, dif2).first;
                phi1 = phi(a1);
                dif1 = dif(a1);
                if (legacy_wolfe(a1, rho, sigma, phi1, phi0, dif1, dif0, a0)) {
                    flag = 0;
                } else if (phi1 < phi0 && phi1 < phi2) {
                    flag = 1;
                } else if (phi1 > phi0) {
                    flag = 2;
                }
                a = a1;
                break;
            }
            case 3: {
                a1 = interp_two_points(a0, a2, phi0, phi2, dif0, dif2).first;
                phi1 = phi(a1);
                dif1 = dif(a1);
                if (legacy_wolfe(a1, rho, sigma, phi1, phi0, dif1, dif0, a0)) {
                    flag = 0;
                } else if (phi1 < phi0 && phi1 < phi2) {
                    flag = 1;
                } else if (dif1 > 0.0) {
                    flag = 3;
                    a2 = a1;
                    phi2 = phi1;
                    dif2 = dif1;
                } else {
                    flag = 2;
                    a0 = a1;
                    phi0 = phi1;
                    dif0 = dif1;
                }
                a = a1;
                break;
            }
            case 4: {
                a1 = a2;
                phi1 = phi2;
                dif1 = dif2;
                double a_max_npd = -1.0;
                if (a_max_npd == -1.0) {
                    a2 *= 2.0;
                }
                while (!mark(a2)) {
                    a_max_npd = a2;
                    a2 = 0.5 * (a1 + a_max_npd);
                }
                phi2 = phi(a2);
                dif2 = dif(a2);
                if (legacy_wolfe(a2, rho, sigma, phi2, phi0, dif2, dif0, a0)) {
                    flag = 0;
                } else if (phi1 < phi2 && phi1 < phi0) {
                    flag = 1;
                } else if (dif2 > 0.0) {
                    flag = 2;
                } else {
                    flag = 4;
                }
                a = a2;
                break;
            }
            default:
                throw std::runtime_error("legacy_line_search_reference: invalid line-search case");
        }
        ++num;
        if (flag == 0) {
            break;
        }
    }
    return a;
}

std::pair<Vec3, int> legacy_bfgs_reference(
    const Mat3& initial_inverse_hessian,
    const Vec3& a0,
    int max_iteration,
    double tol,
    double s,
    double b) {
    int k = 0;
    Vec3 a = a0;
    Mat3 Hessian = initial_inverse_hessian;
    QuasiEntropyResult qe = quasi_entropy4(a, s, b);
    if (!qe.positive_definite) {
        throw std::runtime_error("legacy_bfgs_reference: a0 is not definitive");
    }
    Vec3 grad_qe = qe.grad;
    while (grad_qe.norm() > tol && k < max_iteration) {
        const Vec3 dir = -Hessian * grad_qe;
        auto phi = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).xi;
        };
        auto phi_diff = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).grad.dot(dir);
        };
        auto mark = [a, s, b, dir](double alpha) {
            return quasi_entropy4(a + alpha * dir, s, b).positive_definite;
        };
        const double alpha = legacy_line_search_reference(phi, phi_diff, mark);
        const Vec3 s_dir = alpha * dir;
        a += s_dir;
        const Vec3 grad_new = quasi_entropy4(a, s, b).grad;
        const Vec3 y = grad_new - grad_qe;
        const double ys = y.dot(s_dir);
        if (y.norm() < 1.0e-10 || ys <= 1.0e-10) {
            Hessian = Mat3::Identity();
        } else {
            Hessian = Hessian + (1.0 + (y.transpose() * Hessian * y)(0, 0) / ys) *
                                    (s_dir * s_dir.transpose()) / ys -
                      (s_dir * y.transpose() * Hessian + Hessian * y * s_dir.transpose()) / ys;
            Hessian = 0.5 * (Hessian + Hessian.transpose()).eval();
        }
        grad_qe = grad_new;
        ++k;
    }
    return {a, k};
}

Vec3 initial_closure_a(const Vec3& lambda) {
    const Vec3 theta = lambda.array() + 1.0 / 3.0;
    const double min_theta = theta.minCoeff();
    Vec3 a0;
    a0 << theta(0) + theta(2) - min_theta,
          theta(1) + theta(2) - min_theta,
          2.0 * theta(2) - min_theta;
    return a0;
}

std::pair<ClosureBlocks, ClosureGeometry> closure_build_blocks_from_solution(
    const Vec3& a,
    const Vec3& eigenvalues,
    const Mat3& eigenvectors) {
    ClosureGeometry geom;
    geom.lambda = eigenvalues;
    geom.eigenvectors = eigenvectors;
    geom.s = 1.5 * eigenvalues(0);
    geom.b = 0.5 * (eigenvalues(1) - eigenvalues(2));

    const Eigen::Vector3d n1 = eigenvectors.col(0);
    const Eigen::Vector3d n2 = eigenvectors.col(1);
    const Eigen::Vector3d n3 = eigenvectors.col(2);
    Mat5 V = Mat5::Zero();
    V(0, 0) = n1(0) * n1(0) - 1.0 / 3.0;
    V(0, 1) = n1(1) * n1(1) - n1(2) * n1(2);
    V(0, 2) = n1(0) * n1(1);
    V(0, 3) = n1(0) * n1(2);
    V(0, 4) = n1(1) * n1(2);

    V(1, 0) = n2(0) * n2(0) - n3(0) * n3(0);
    V(1, 1) = n2(1) * n2(1) - n2(2) * n2(2) - n3(1) * n3(1) + n3(2) * n3(2);
    V(1, 2) = n2(0) * n2(1) - n3(0) * n3(1);
    V(1, 3) = n2(0) * n2(2) - n3(0) * n3(2);
    V(1, 4) = n2(1) * n2(2) - n3(1) * n3(2);

    V(2, 0) = n1(0) * n2(0);
    V(2, 1) = n1(1) * n2(1) - n1(2) * n2(2);
    V(2, 2) = 0.5 * (n1(0) * n2(1) + n1(1) * n2(0));
    V(2, 3) = 0.5 * (n1(0) * n2(2) + n1(2) * n2(0));
    V(2, 4) = 0.5 * (n1(1) * n2(2) + n1(2) * n2(1));

    V(3, 0) = n1(0) * n3(0);
    V(3, 1) = n1(1) * n3(1) - n1(2) * n3(2);
    V(3, 2) = 0.5 * (n1(0) * n3(1) + n1(1) * n3(0));
    V(3, 3) = 0.5 * (n1(0) * n3(2) + n1(2) * n3(0));
    V(3, 4) = 0.5 * (n1(1) * n3(2) + n1(2) * n3(1));

    V(4, 0) = n2(0) * n3(0);
    V(4, 1) = n2(1) * n3(1) - n2(2) * n3(2);
    V(4, 2) = 0.5 * (n2(0) * n3(1) + n2(1) * n3(0));
    V(4, 3) = 0.5 * (n2(0) * n3(2) + n2(2) * n3(0));
    V(4, 4) = 0.5 * (n2(1) * n3(2) + n2(2) * n3(1));

    V.col(0) *= 1.5;
    V.col(1) *= 0.5;
    V.col(2) *= 2.0;
    V.col(3) *= 2.0;
    V.col(4) *= 2.0;
    geom.V = V;

    const ClosureBasis X = closure_basis_matrices();
    ClosureBlocks blocks;
    blocks.Q4 = V.transpose() * (a(0) * X.X4 + a(1) * X.X5 + a(2) * X.X6) * V;
    blocks.m4P = 1.0 / 15.0 * X.X1 + 2.0 * blocks.Q4;
    blocks.M = V.transpose() * (-2.0 / 15.0 * X.X1 -
                                4.0 / 7.0 * (geom.s * X.X2 + geom.b * X.X3)) *
                   V -
               4.0 * blocks.Q4;
    blocks.M = 0.5 * (blocks.M + blocks.M.transpose()).eval();
    blocks.M_inv = blocks.M.inverse();
    blocks.M_inv = 0.5 * (blocks.M_inv + blocks.M_inv.transpose()).eval();
    blocks.B = blocks.m4P;
    return {blocks, geom};
}

std::pair<ClosurePoint, ClosureSolveInfo> closure_solve_from_q(
    const Mat3& Qin,
    const ClosureBfgsOptions& opts) {
    const Mat3 Q = normalize_Q(Qin);
    Eigen::SelfAdjointEigenSolver<Mat3> es(Q);
    if (es.info() != Eigen::Success) {
        throw std::runtime_error("closure_solve_from_q: eigen decomposition failed");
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
    sorted_lambda.array() -= sorted_lambda.mean();

    ClosureSolveInfo info;
    info.lambda = sorted_lambda;
    info.eigenvectors = sorted_V;
    info.q_admissible = (sorted_lambda.array() > -1.0 / 3.0).all() &&
                        (sorted_lambda.array() < 2.0 / 3.0).all();
    info.distance_to_lower = (sorted_lambda.array() + 1.0 / 3.0).minCoeff();
    info.distance_to_upper = (2.0 / 3.0 - sorted_lambda.array()).minCoeff();
    if (!info.q_admissible) {
        info.status = "failed";
        info.failure_reason = "q_not_admissible";
        ClosurePoint failed;
        failed.eigenvalues = sorted_lambda;
        failed.eigenvectors = sorted_V;
        failed.q_admissible = false;
        failed.distance_to_lower = info.distance_to_lower;
        failed.distance_to_upper = info.distance_to_upper;
        return {failed, info};
    }

    const double s = 1.5 * sorted_lambda(0);
    const double b = 0.5 * (sorted_lambda(1) - sorted_lambda(2));
    const Vec3 a0 = initial_closure_a(sorted_lambda);
    auto [a, bfgs_info] = closure_bfgs_linesearch_solver(a0, s, b, opts);
    info.bfgs = bfgs_info;
    info.status = bfgs_info.status;
    if (!bfgs_info.success) {
        info.failure_reason = bfgs_info.reason;
        ClosurePoint failed;
        failed.eigenvalues = sorted_lambda;
        failed.eigenvectors = sorted_V;
        failed.q_admissible = true;
        failed.distance_to_lower = info.distance_to_lower;
        failed.distance_to_upper = info.distance_to_upper;
        return {failed, info};
    }

    auto [blocks, geom] = closure_build_blocks_from_solution(a, sorted_lambda, sorted_V);
    ClosurePoint closure;
    closure.a = a;
    closure.blocks = blocks;
    closure.eigenvalues = sorted_lambda;
    closure.eigenvectors = sorted_V;
    closure.q_admissible = true;
    closure.distance_to_lower = info.distance_to_lower;
    closure.distance_to_upper = info.distance_to_upper;
    closure.s = geom.s;
    closure.b = geom.b;
    closure.objective_value = bfgs_info.objective_final;
    closure.grad_norm = bfgs_info.grad_norm_final;
    info.failure_reason.clear();
    return {closure, info};
}

std::pair<ClosurePoint, ClosureSolveInfo> closure_solve_from_q5(
    const Vec5& q,
    const ClosureBfgsOptions& opts) {
    return closure_solve_from_q(q5_to_Qmat(q), opts);
}

}  // namespace be2
