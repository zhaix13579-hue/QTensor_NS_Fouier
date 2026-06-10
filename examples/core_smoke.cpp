#include "be2/solver.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double norm2(const std::vector<double>& x) {
    double sum = 0.0;
    for (double v : x) {
        sum += v * v;
    }
    return std::sqrt(sum);
}

double field_norm(const be2::Field& f) {
    return norm2(f.data);
}

}  // namespace

int main() {
    const be2::PeriodicOps ops = be2::make_periodic_ops(3, 3, 2.0 * kPi, 2.0 * kPi);
    be2::Field q_cur = be2::make_qfield(3, 3);
    be2::Field q_prev = be2::make_qfield(3, 3);
    be2::Field v_cur = be2::make_vfield(3, 3);
    be2::Field v_prev = be2::make_vfield(3, 3);
    be2::Field p_cur = be2::make_scalar_field(3, 3);

    for (int i = 0; i < ops.nx; ++i) {
        for (int j = 0; j < ops.ny; ++j) {
            const double x = ops.x[static_cast<size_t>(i)];
            const double y = ops.y[static_cast<size_t>(j)];
            for (int c = 1; c <= 5; ++c) {
                q_cur(j, i, c - 1) =
                    0.010 * c * std::sin(c * x) +
                    0.003 * (6 - c) * std::cos((c + 1) * y) +
                    0.0015 * c * std::cos(x - y);
                q_prev(j, i, c - 1) =
                    0.009 * c * std::sin(c * x + 0.1) +
                    0.0025 * (6 - c) * std::cos((c + 1) * y - 0.08) +
                    0.001 * c * std::cos(x + y);
            }
            v_cur(j, i, 0) = 0.12 * std::sin(x) + 0.03 * std::cos(y);
            v_cur(j, i, 1) = 0.09 * std::cos(x) - 0.08 * std::sin(y);
            v_cur(j, i, 2) = 0.025 * std::sin(x - y) + 0.012 * std::cos(2.0 * x);
            v_prev(j, i, 0) = 0.11 * std::sin(x + 0.1) + 0.025 * std::cos(y - 0.2);
            v_prev(j, i, 1) = 0.08 * std::cos(x - 0.05) - 0.07 * std::sin(y + 0.1);
            v_prev(j, i, 2) = 0.02 * std::sin(x - y + 0.2) + 0.010 * std::cos(2.0 * x - y);
            p_cur(j, i, 0) = 0.05 * std::sin(x - y) + 0.02 * std::cos(2.0 * x + y);
        }
    }

    be2::PeriodicParams params;
    params.dt = 0.01;
    params.rho_s = 1.2;
    params.eta = 0.7;
    params.c = 0.9;
    params.zeta = 1.1;
    params.I22 = 0.8;
    params.m0 = 1.4;
    params.chemistry.c24 = 0.03;

    be2::ResidualOptions residual_opts;
    residual_opts.radau_nq = 3;

    be2::NewtonOptions newton_opts;
    newton_opts.gmres.tol = 1.0e-6;
    newton_opts.gmres.maxit = 8;
    newton_opts.newton_smoke_max_iter = 2;
    newton_opts.newton_smoke_res_tol = 1.0e-12;

    const auto result = be2::step2_newton_smoke(
        q_prev, q_cur, v_prev, v_cur, p_cur, ops, params, residual_opts, newton_opts);
    const be2::StepState& state = result.first;
    const be2::StepInfo& info = result.second;

    std::cout << std::setprecision(16);
    std::cout << "step_accepted " << info.step_accepted << "\n";
    std::cout << "reason " << info.reason << "\n";
    std::cout << "newton_iterations " << info.solve_info.iterations << "\n";
    std::cout << "initial_residual " << info.initial_residual_norm << "\n";
    std::cout << "final_residual " << info.final_residual_norm << "\n";
    std::cout << "div_before_projection " << info.div_before_projection << "\n";
    std::cout << "div_after_projection " << info.div_after_projection << "\n";
    std::cout << "q_norm " << field_norm(state.q_cur) << "\n";
    std::cout << "v_norm " << field_norm(state.v_cur) << "\n";
    std::cout << "p_norm " << field_norm(state.p_cur) << "\n";

    if (!info.step_accepted || !info.used_analytic_jvp || !info.q_admissible) {
        return 1;
    }
    if (!std::isfinite(info.final_residual_norm) || info.final_residual_norm >= info.initial_residual_norm) {
        return 2;
    }
    if (!std::isfinite(info.div_after_projection) || info.div_after_projection > 1.0e-10) {
        return 3;
    }
    return 0;
}
