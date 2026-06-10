#include "timestepper.hpp"
#include "dirichlet.hpp"
#include "physics.hpp"
#include "io.hpp"
#include "legendre.hpp"
#include "mobility.hpp"
#include "parallel.hpp"
#include "quadrature.hpp"
#include "quasi.hpp"
#include "gmres.hpp"
#include "initial_conditions.hpp"
#include "legendre_utils.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace qtensor {
namespace {

// ====== 内部辅助函数 ======

double elapsed_seconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

struct CachedCollocationRule {
    Eigen::VectorXd s_nodes;
    Eigen::VectorXd omega;
};

const CachedCollocationRule& cached_newton_collocation_rule(int n_integral) {
    static int cached_n_integral = -1;
    static CachedCollocationRule rule;
    if (cached_n_integral != n_integral) {
        std::tie(rule.s_nodes, rule.omega) = newton_collocation_rule(n_integral);
        cached_n_integral = n_integral;
    }
    return rule;
}

void zero_boundary(Eigen::VectorXd& v, const LegendreDirichletDisc& disc) {
    for (int dof : disc.boundary_dofs) {
        v(dof) = 0.0;
    }
}

void fill_boundary_residual(Eigen::VectorXd& F,
                            const Eigen::VectorXd& qnew,
                            const LegendreDirichletDisc& disc,
                            const Eigen::VectorXd& qbc) {
    for (int dof : disc.boundary_dofs) {
        F(dof) = qnew(dof) - qbc(dof);
    }
}

void apply_boundary_in_place(Eigen::VectorXd& q,
                             const LegendreDirichletDisc& disc,
                             const Eigen::VectorXd& qbc) {
    for (int dof : disc.boundary_dofs) {
        q(dof) = qbc(dof);
    }
}

double newton_physical_line_search(const Eigen::VectorXd& q,
                                   const Eigen::VectorXd& w,
                                   const LegendreDirichletDisc& disc) {
    double alpha = 1.0;
    while (true) {
        Eigen::VectorXd q_trial = q - alpha * w;
        for (int dof : disc.boundary_dofs) {
            q_trial(dof) = q(dof);
        }
        if (quasi_entropy2_flag(q_trial)) {
            return alpha;
        }
        alpha *= 0.5;
        if (alpha < 1.0e-12) {
            throw std::runtime_error("Line search failed to keep Q inside the physical region.");
        }
    }
}

double newton_relative_residual_value(double residual,
                                      double initial_residual,
                                      const SolverParams& params) {
    if (residual <= params.newton_abs_tol || initial_residual == 0.0) {
        return 0.0;
    }
    return residual / initial_residual;
}

std::string format_scientific(double value) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(17) << value;
    return out.str();
}

std::string newton_residual_history_tail(const Eigen::VectorXd& history) {
    if (history.size() == 0) {
        return "[]";
    }
    const int size = static_cast<int>(history.size());
    const int start = std::max(0, size - 8);
    std::ostringstream out;
    out << std::scientific << std::setprecision(17) << "[";
    if (start > 0) {
        out << "...";
    }
    for (int i = start; i < size; ++i) {
        if (i > start) {
            out << ", ";
        }
        out << history(i);
    }
    out << "]";
    return out.str();
}

bool newton_has_converged(double residual,
                          double initial_residual,
                          const SolverParams& params) {
    return residual <= params.newton_abs_tol ||
           newton_relative_residual_value(residual, initial_residual, params) <=
               params.newton_tol;
}

void assert_newton_converged(int step,
                             const MobilityDiagnostics& diag,
                             const SolverParams& params) {
    if (diag.newton_converged) {
        return;
    }
    throw std::runtime_error(
        "Newton did not converge at step " + std::to_string(step) +
        ". initial residual = " + format_scientific(diag.newton_initial_residual) +
        ", final residual = " + format_scientific(diag.newton_final_residual) +
        ", relative residual = " + format_scientific(diag.newton_relative_residual) +
        ", relative tol = " + format_scientific(params.newton_tol) +
        ", absolute tol = " + format_scientific(params.newton_abs_tol) +
        ", residual history tail = " +
        newton_residual_history_tail(diag.newton_residual_history) + ".");
}

void attach_newton_history(MobilityDiagnostics& diag,
                           double n0,
                           double final_residual,
                           bool converged,
                           int lin_iter,
                           const std::vector<double>& residual_history,
                           const std::vector<double>& alpha_history,
                           const std::vector<double>& relres_history,
                           const std::vector<int>& iter_history,
                           const SolverParams& params) {
    diag.newton_initial_residual = n0;
    diag.newton_final_residual = final_residual;
    diag.newton_relative_residual = newton_relative_residual_value(final_residual, n0, params);
    diag.newton_absolute_tol = params.newton_abs_tol;
    diag.newton_relative_tol = params.newton_tol;
    diag.newton_converged = converged;
    diag.gmres_total_iter = lin_iter;

    const int rs = static_cast<int>(residual_history.size());
    diag.newton_residual_history = Eigen::Map<const Eigen::VectorXd>(residual_history.data(), rs);
    diag.newton_alpha_history = Eigen::Map<const Eigen::VectorXd>(alpha_history.data(), static_cast<int>(alpha_history.size()));
    diag.gmres_relres_history = Eigen::Map<const Eigen::VectorXd>(relres_history.data(), static_cast<int>(relres_history.size()));
    {
        const int niter = static_cast<int>(iter_history.size());
        diag.gmres_iter_history.resize(niter);
        for (int i = 0; i < niter; ++i) {
            diag.gmres_iter_history(i) = iter_history[static_cast<std::size_t>(i)];
        }
    }
}

double boundary_error(const Eigen::VectorXd& q,
                      const LegendreDirichletDisc& disc,
                      double t,
                      AnchoringType anchoring) {
    Eigen::VectorXd qbc = dirichlet_values(disc, t, anchoring);
    double err = 0.0;
    for (int dof : disc.boundary_dofs) {
        err = std::max(err, std::abs(q(dof) - qbc(dof)));
    }
    return err;
}

double relative_change(const Eigen::VectorXd& qnew, const Eigen::VectorXd& qold) {
    return (qnew - qold).norm() / std::max(1.0, qold.norm());
}

double energy_relative_change(double enew, double eold) {
    return std::abs(enew - eold) / std::max(1.0, std::abs(eold));
}

bool update_steady_stop(int step,
                        double q_rel_change,
                        double energy_rel_change,
                        const SolverParams& params,
                        int& steady_counter) {
    if (!params.enable_steady_stop || step < params.steady_min_steps) {
        steady_counter = 0;
        return false;
    }
    if (q_rel_change <= params.steady_q_rel_tol &&
        energy_rel_change <= params.steady_energy_rel_tol) {
        ++steady_counter;
    } else {
        steady_counter = 0;
    }
    return steady_counter >= params.steady_patience;
}

void shrink_stats_to_actual_steps(ReferenceStats& stats, int actual_steps) {
    stats.energy.conservativeResize(actual_steps + 1);
    stats.boundary_error.conservativeResize(actual_steps + 1);
    stats.step_seconds.conservativeResize(actual_steps);
    stats.nnewton.conservativeResize(actual_steps);
    stats.nlinear.conservativeResize(actual_steps);
    stats.newton_initial_residual.conservativeResize(actual_steps);
    stats.newton_final_residual.conservativeResize(actual_steps);
    stats.newton_relative_residual.conservativeResize(actual_steps);
    stats.newton_converged.conservativeResize(actual_steps);
    stats.q_relative_change.conservativeResize(actual_steps);
    stats.energy_relative_change.conservativeResize(actual_steps);
    stats.assembly_seconds.conservativeResize(actual_steps);
    stats.m4tensor_seconds.conservativeResize(actual_steps);
    stats.newton_solve_seconds.conservativeResize(actual_steps);
    stats.non_mobility_seconds.conservativeResize(actual_steps);
    stats.m4tensor_calls.conservativeResize(actual_steps);
    stats.m4tensor_iter_total.conservativeResize(actual_steps);
    stats.m4tensor_line_search_steps_total.conservativeResize(actual_steps);
    stats.m4tensor_wall_max.conservativeResize(actual_steps);
    stats.m4tensor_iter_mean.conservativeResize(actual_steps);
    stats.m4tensor_iter_max.conservativeResize(actual_steps);
    stats.projection_count.conservativeResize(actual_steps);
    stats.parallel_worker_count.conservativeResize(actual_steps);
    stats.operator_worker_count.conservativeResize(actual_steps);
}

}  // namespace

// ====== 残差函数 ======

Eigen::VectorXd legendre_dirichlet_residual_first(const Eigen::VectorXd& qnew,
                                                  const Eigen::VectorXd& b_right,
                                                  const Eigen::MatrixXd& M_inv,
                                                  const LegendreDirichletDisc& disc,
                                                  const SolverParams& params,
                                                  const Eigen::VectorXd& qbc) {
    Eigen::VectorXd F = apply_mobility_blocks_legendre(M_inv, qnew) +
                        params.dt * nu_plus_legendre_c24_zero(qnew, disc, params.c21, params.c22) -
                        b_right;
    fill_boundary_residual(F, qnew, disc, qbc);
    return F;
}

Eigen::VectorXd legendre_dirichlet_residual_second(const Eigen::VectorXd& qcur,
                                                   const Eigen::VectorXd& qnew,
                                                   const Eigen::VectorXd& b_right,
                                                   const Eigen::MatrixXd& M_inv,
                                                   const LegendreDirichletDisc& disc,
                                                   const SolverParams& params,
                                                   const Eigen::VectorXd& qbc) {
    const CachedCollocationRule& rule = cached_newton_collocation_rule(params.N_integral);
    Eigen::VectorXd F = apply_mobility_blocks_legendre(M_inv, qnew) - b_right;
    Eigen::VectorXd dq = qnew - qcur;
    // 预分配 q_s，在循环内重用
    Eigen::VectorXd q_s = qcur;
    for (int r = 0; r < rule.s_nodes.size(); ++r) {
        q_s = qcur + rule.s_nodes(r) * dq;
        F += params.dt * rule.omega(r) *
             nu_plus_legendre_c24_zero(q_s, disc, params.c21, params.c22);
    }
    fill_boundary_residual(F, qnew, disc, qbc);
    return F;
}

// ====== Jacobian-vector 乘积 ======

Eigen::VectorXd jacobi_g_legendre_dirichlet(const Eigen::VectorXd& w,
                                            const DnuPlusLegendreCache& dnu_cache,
                                            const Eigen::MatrixXd& M_inv,
                                            const LegendreDirichletDisc& disc,
                                            const SolverParams& params) {
    Eigen::VectorXd w_free = w;
    zero_boundary(w_free, disc);
    Eigen::VectorXd Jw =
        apply_mobility_blocks_legendre(M_inv, w_free) +
        params.dt * dnu_plus_legendre_c24_zero(dnu_cache, w_free, disc);
    for (int dof : disc.boundary_dofs) {
        Jw(dof) = w(dof);
    }
    return Jw;
}

Eigen::VectorXd jacobi_g_2order_legendre_dirichlet(const Eigen::VectorXd& w,
                                                   const std::vector<DnuPlusLegendreCache>& dnu_caches,
                                                   const Eigen::VectorXd& dnu_weights,
                                                   const Eigen::MatrixXd& M_inv,
                                                   const LegendreDirichletDisc& disc,
                                                   const SolverParams& params) {
    Eigen::VectorXd w_free = w;
    zero_boundary(w_free, disc);
    Eigen::VectorXd Jw = apply_mobility_blocks_legendre(M_inv, w_free);
    for (int r = 0; r < static_cast<int>(dnu_caches.size()); ++r) {
        Jw += params.dt * dnu_weights(r) *
              dnu_plus_legendre_c24_zero(dnu_caches[static_cast<std::size_t>(r)], w_free, disc);
    }
    for (int dof : disc.boundary_dofs) {
        Jw(dof) = w(dof);
    }
    return Jw;
}

// ====== 时间步函数 ======

StepResult qtensor_first_step_legendre_dirichlet(const Eigen::VectorXd& q0,
                                                 const LegendreDirichletDisc& disc,
                                                 const SolverParams& params,
                                                 const std::vector<Eigen::Vector3d>* a_i,
                                                 int step_index,
                                                 bool keep_m_eigenvalues) {
    if (params.c24 != 0.0) {
        throw std::runtime_error("This Legendre-Dirichlet implementation currently supports c24 = 0.");
    }

    StepResult step;
    const double t_new = step_index * params.dt;
    const Eigen::VectorXd qbc = dirichlet_values(disc, t_new, params.anchoring);
    MobilityResult mobility = assemble_mobility_legendre(
        q0, disc, a_i, step_index, params.epsilon_projection, params.parallel_m4tensor,
        params.parallel_workers, keep_m_eigenvalues);
    step.a_now = mobility.a_now;
    step.diag = mobility.diag;

    Eigen::VectorXd b_right = apply_mobility_blocks_legendre(mobility.M_inv, q0) +
                              params.dt * mu_minus_legendre_c24_zero(q0, params.c02);
    Eigen::VectorXd qnew = q0;
    apply_boundary_in_place(qnew, disc, qbc);
    Eigen::VectorXd F =
        legendre_dirichlet_residual_first(qnew, b_right, mobility.M_inv, disc, params, qbc);

    const double n0 = F.norm();
    double newton_residual = n0;
    bool newton_converged = newton_has_converged(n0, n0, params);
    int lin_iter = 0;
    int niter_used = 0;
    std::vector<double> residual_history = {n0};
    residual_history.reserve(static_cast<std::size_t>(params.newton_maxit + 1));
    std::vector<double> alpha_history;
    alpha_history.reserve(static_cast<std::size_t>(params.newton_maxit));
    std::vector<double> relres_history;
    relres_history.reserve(static_cast<std::size_t>(params.newton_maxit));
    std::vector<int> iter_history;
    iter_history.reserve(static_cast<std::size_t>(params.newton_maxit));

    for (int niter = 1; niter <= params.newton_maxit && !newton_converged; ++niter) {
        DnuPlusLegendreCache dnu_cache =
            make_dnu_plus_legendre_cache(qnew, disc, params.c21, params.c22);
        auto A_fun = [&](const Eigen::VectorXd& v) {
            return jacobi_g_legendre_dirichlet(v, dnu_cache, mobility.M_inv, disc, params);
        };
        auto P_fun = [&](const Eigen::VectorXd& v) {
            return apply_mobility_blocks_legendre(mobility.M, v);
        };
        detail::GmresResult gmres =
            detail::gmres_left_preconditioned(A_fun, F, params.linear_tol, params.linear_maxit, P_fun,
                                              params.linear_restart);
        lin_iter += gmres.total_iter;
        relres_history.push_back(gmres.relres);
        iter_history.push_back(gmres.total_iter);
        if (gmres.flag != 0) {
            throw std::runtime_error("GMRES failed in first Legendre-Dirichlet step.");
        }

        Eigen::VectorXd w = std::move(gmres.x);
        zero_boundary(w, disc);
        const double alpha = newton_physical_line_search(qnew, w, disc);
        alpha_history.push_back(alpha);
        qnew -= alpha * w;
        apply_boundary_in_place(qnew, disc, qbc);

        F = legendre_dirichlet_residual_first(qnew, b_right, mobility.M_inv, disc, params, qbc);
        newton_residual = F.norm();
        residual_history.push_back(newton_residual);
        niter_used = niter;
        if (newton_has_converged(newton_residual, n0, params)) {
            newton_converged = true;
        }
    }

    step.q = qnew;
    if (keep_m_eigenvalues) {
        step.M_eigenvalues = std::move(mobility.M_eigenvalues);
    }
    step.niter = niter_used;
    step.lin_iter = lin_iter;
    attach_newton_history(step.diag, n0, newton_residual, newton_converged, lin_iter,
                          residual_history, alpha_history, relres_history, iter_history, params);
    return step;
}

StepResult qtensor_step_legendre_dirichlet(const Eigen::VectorXd& qprev,
                                           const Eigen::VectorXd& qcur,
                                           const LegendreDirichletDisc& disc,
                                           const SolverParams& params,
                                           const std::vector<Eigen::Vector3d>* a_i,
                                           int step_index,
                                           bool keep_m_eigenvalues) {
    if (params.c24 != 0.0) {
        throw std::runtime_error("This Legendre-Dirichlet implementation currently supports c24 = 0.");
    }

    StepResult step;
    const double t_new = step_index * params.dt;
    const Eigen::VectorXd qbc = dirichlet_values(disc, t_new, params.anchoring);
    Eigen::VectorXd qbar = 1.5 * qcur - 0.5 * qprev;
    MobilityResult mobility = assemble_mobility_legendre(
        qbar, disc, a_i, step_index, params.epsilon_projection, params.parallel_m4tensor,
        params.parallel_workers, keep_m_eigenvalues);
    step.a_now = mobility.a_now;
    step.diag = mobility.diag;

    Eigen::VectorXd b_right = apply_mobility_blocks_legendre(mobility.M_inv, qcur) +
                              params.dt * mu_minus_legendre_c24_zero(qbar, params.c02);
    Eigen::VectorXd qnew = qcur;
    apply_boundary_in_place(qnew, disc, qbc);
    Eigen::VectorXd F = legendre_dirichlet_residual_second(qcur, qnew, b_right, mobility.M_inv,
                                                           disc, params, qbc);

    const double n0 = F.norm();
    double newton_residual = n0;
    bool newton_converged = newton_has_converged(n0, n0, params);
    int lin_iter = 0;
    int niter_used = 0;
    std::vector<double> residual_history = {n0};
    residual_history.reserve(static_cast<std::size_t>(params.newton_maxit + 1));
    std::vector<double> alpha_history;
    alpha_history.reserve(static_cast<std::size_t>(params.newton_maxit));
    std::vector<double> relres_history;
    relres_history.reserve(static_cast<std::size_t>(params.newton_maxit));
    std::vector<int> iter_history;
    iter_history.reserve(static_cast<std::size_t>(params.newton_maxit));

    for (int niter = 1; niter <= params.newton_maxit && !newton_converged; ++niter) {
        const CachedCollocationRule& rule = cached_newton_collocation_rule(params.N_integral);
        Eigen::VectorXd dq = qnew - qcur;
        Eigen::VectorXd q_s = qcur;
        std::vector<DnuPlusLegendreCache> dnu_caches;
        dnu_caches.reserve(static_cast<std::size_t>(rule.s_nodes.size()));
        Eigen::VectorXd dnu_weights(rule.s_nodes.size());
        for (int r = 0; r < rule.s_nodes.size(); ++r) {
            const double s_val = rule.s_nodes(r);
            q_s = qcur + s_val * dq;
            dnu_caches.push_back(
                make_dnu_plus_legendre_cache(q_s, disc, params.c21, params.c22));
            dnu_weights(r) = rule.omega(r) * s_val;
        }
        auto A_fun = [&](const Eigen::VectorXd& v) {
            return jacobi_g_2order_legendre_dirichlet(v, dnu_caches, dnu_weights,
                                                      mobility.M_inv, disc, params);
        };
        auto P_fun = [&](const Eigen::VectorXd& v) {
            return apply_mobility_blocks_legendre(mobility.M, v);
        };
        detail::GmresResult gmres =
            detail::gmres_left_preconditioned(A_fun, F, params.linear_tol, params.linear_maxit, P_fun,
                                              params.linear_restart);
        lin_iter += gmres.total_iter;
        relres_history.push_back(gmres.relres);
        iter_history.push_back(gmres.total_iter);
        if (gmres.flag != 0) {
            throw std::runtime_error("GMRES failed in second-order Legendre-Dirichlet step.");
        }

        Eigen::VectorXd w = std::move(gmres.x);
        zero_boundary(w, disc);
        const double alpha = newton_physical_line_search(qnew, w, disc);
        alpha_history.push_back(alpha);
        qnew -= alpha * w;
        apply_boundary_in_place(qnew, disc, qbc);

        F = legendre_dirichlet_residual_second(qcur, qnew, b_right, mobility.M_inv, disc, params,
                                               qbc);
        newton_residual = F.norm();
        residual_history.push_back(newton_residual);
        niter_used = niter;
        if (newton_has_converged(newton_residual, n0, params)) {
            newton_converged = true;
        }
    }

    step.q = qnew;
    if (keep_m_eigenvalues) {
        step.M_eigenvalues = std::move(mobility.M_eigenvalues);
    }
    step.niter = niter_used;
    step.lin_iter = lin_iter;
    attach_newton_history(step.diag, n0, newton_residual, newton_converged, lin_iter,
                          residual_history, alpha_history, relres_history, iter_history, params);
    return step;
}

// ====== 主求解循环 ======

ReferenceResult run_reference_solution(const SolverParams& input_params) {
    SolverParams params = input_params;
    if (params.Nt < 1) {
        throw std::invalid_argument("Nt must be at least 1.");
    }
    params.dt = params.time / static_cast<double>(params.Nt);
    if (params.linear_maxit <= 0) {
        params.linear_maxit = 5 * params.N * params.N;
    }
    if (params.save_m_eigenvalues && params.m_eigenvalue_dir.empty()) {
        params.m_eigenvalue_dir =
            (std::filesystem::path(params.output_dir) / "m_eigenvalues").string();
    }
    configure_parallel_runtime(params.parallel_workers, params.parallel_operator);
    const int requested_step = params.Nt;
    const int max_step =
        (params.stop_step > 0) ? std::min(params.Nt, params.stop_step) : params.Nt;

    ReferenceResult result;
    result.params = params;
    result.disc = legendre_dirichlet_discretization(params.N);
    result.q0 = initial_condition_values(result.disc, params, 0.0);
    result.q0 = apply_dirichlet_boundary(result.q0, result.disc, 0.0, params.anchoring);

    const int history_digits = qn_history_digits(params.Nt);
    const std::filesystem::path qn_history_dir(params.qn_history_dir);
    const int m_eigenvalue_digits = qn_history_digits(params.Nt);
    const std::filesystem::path m_eigenvalue_dir(params.m_eigenvalue_dir);
    if (params.save_qn_history) {
        write_qn_history_index(qn_history_dir, max_step, history_digits, params.dt,
                               max_step * params.dt, static_cast<int>(result.q0.size()),
                               result.disc.n, requested_step);
        write_qn_step_mat_v5(qn_step_filename(qn_history_dir, 0, history_digits), result.q0, 0,
                             0.0);
    }
    if (params.save_m_eigenvalues) {
        write_m_eigenvalue_history_index(m_eigenvalue_dir, max_step, m_eigenvalue_digits,
                                         params.dt, max_step * params.dt,
                                         result.disc.n * result.disc.n, result.disc.n,
                                         requested_step);
    }

    ReferenceStats stats;
    stats.requested_steps = requested_step;
    stats.energy =
        Eigen::VectorXd::Constant(max_step + 1, std::numeric_limits<double>::quiet_NaN());
    stats.boundary_error =
        Eigen::VectorXd::Constant(max_step + 1, std::numeric_limits<double>::quiet_NaN());
    stats.step_seconds =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.nnewton = Eigen::VectorXi::Zero(max_step);
    stats.nlinear = Eigen::VectorXi::Zero(max_step);
    stats.newton_initial_residual =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.newton_final_residual =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.newton_relative_residual =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.newton_converged = Eigen::VectorXi::Zero(max_step);
    stats.q_relative_change =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.energy_relative_change =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.assembly_seconds =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.m4tensor_seconds =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.newton_solve_seconds =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.non_mobility_seconds =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.m4tensor_calls = Eigen::VectorXi::Zero(max_step);
    stats.m4tensor_iter_total = Eigen::VectorXi::Zero(max_step);
    stats.m4tensor_line_search_steps_total = Eigen::VectorXi::Zero(max_step);
    stats.m4tensor_wall_max =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.m4tensor_iter_mean =
        Eigen::VectorXd::Constant(max_step, std::numeric_limits<double>::quiet_NaN());
    stats.m4tensor_iter_max = Eigen::VectorXi::Zero(max_step);
    stats.projection_count = Eigen::VectorXi::Zero(max_step);
    stats.parallel_worker_count = Eigen::VectorXi::Ones(max_step);
    stats.operator_worker_count = Eigen::VectorXi::Ones(max_step);

    stats.energy(0) = total_energy_legendre(result.q0, result.disc, params.c02, params.c21,
                                            params.c22, params.c24);
    stats.boundary_error(0) = boundary_error(result.q0, result.disc, 0.0, params.anchoring);

    auto record_step_stats = [&](int step_number,
                                 const StepResult& step_result,
                                 double step_seconds) {
        const int idx = step_number - 1;
        stats.step_seconds(idx) = step_seconds;
        stats.nnewton(idx) = step_result.niter;
        stats.nlinear(idx) = step_result.lin_iter;
        stats.newton_initial_residual(idx) = step_result.diag.newton_initial_residual;
        stats.newton_final_residual(idx) = step_result.diag.newton_final_residual;
        stats.newton_relative_residual(idx) = step_result.diag.newton_relative_residual;
        stats.newton_converged(idx) = step_result.diag.newton_converged ? 1 : 0;
        stats.assembly_seconds(idx) = step_result.diag.assembly_wall_seconds;
        stats.m4tensor_seconds(idx) = step_result.diag.m4tensor_wall_seconds;
        stats.newton_solve_seconds(idx) =
            std::max(stats.step_seconds(idx) - stats.assembly_seconds(idx), 0.0);
        stats.non_mobility_seconds(idx) = stats.newton_solve_seconds(idx);
        stats.m4tensor_calls(idx) = step_result.diag.m4tensor_calls;
        stats.m4tensor_iter_total(idx) = step_result.diag.m4tensor_iter_total;
        stats.m4tensor_line_search_steps_total(idx) =
            step_result.diag.m4tensor_line_search_steps_total;
        stats.m4tensor_wall_max(idx) = step_result.diag.m4tensor_wall_max;
        stats.m4tensor_iter_mean(idx) = step_result.diag.m4tensor_iter_mean;
        stats.m4tensor_iter_max(idx) = step_result.diag.m4tensor_iter_max;
        stats.projection_count(idx) = step_result.diag.projection_count;
        stats.parallel_worker_count(idx) = step_result.diag.parallel_worker_count;
        stats.operator_worker_count(idx) = operator_runtime_workers();
    };

    auto print_step = [&](int step_number, const StepResult& step_result) {
        const int idx = step_number - 1;
        std::cout << "step " << step_number << "/" << requested_step
                  << ", t = " << step_number * params.dt
                  << ", E = " << stats.energy(step_number)
                  << ", dE = " << stats.energy(step_number) - stats.energy(step_number - 1)
                  << ", bc = " << stats.boundary_error(step_number)
                  << ", q_rel = " << stats.q_relative_change(idx)
                  << ", energy_rel = " << stats.energy_relative_change(idx)
                  << ", Newton = " << step_result.niter
                  << ", GMRES = " << step_result.lin_iter
                  << ", Newton rel = " << step_result.diag.newton_relative_residual
                  << ", conv = " << step_result.diag.newton_converged << "\n";
    };

    const auto total_start = std::chrono::steady_clock::now();
    const auto first_start = std::chrono::steady_clock::now();
    StepResult first =
        qtensor_first_step_legendre_dirichlet(result.q0, result.disc, params, nullptr, 1,
                                              params.save_m_eigenvalues);
    assert_newton_converged(1, first.diag, params);
    record_step_stats(1, first, elapsed_seconds(first_start));
    stats.energy(1) = total_energy_legendre(first.q, result.disc, params.c02, params.c21,
                                            params.c22, params.c24);
    stats.boundary_error(1) =
        boundary_error(first.q, result.disc, params.dt, params.anchoring);
    stats.q_relative_change(0) = relative_change(first.q, result.q0);
    stats.energy_relative_change(0) = energy_relative_change(stats.energy(1), stats.energy(0));
    if (params.save_qn_history) {
        write_qn_step_mat_v5(qn_step_filename(qn_history_dir, 1, history_digits), first.q, 1,
                             params.dt);
    }
    if (params.save_m_eigenvalues) {
        write_m_eigenvalue_step_csv(
            m_eigenvalue_step_filename(m_eigenvalue_dir, 1, m_eigenvalue_digits),
            first.M_eigenvalues, 1, params.dt);
    }
    print_step(1, first);

    Eigen::VectorXd qprev = result.q0;
    Eigen::VectorXd qcur = first.q;
    std::vector<Eigen::Vector3d> a_now = first.a_now;
    int actual_step = 1;
    bool stopped_early = false;
    std::string stop_reason = "completed_requested_steps";
    int steady_counter = 0;
    if (update_steady_stop(1, stats.q_relative_change(0), stats.energy_relative_change(0),
                           params, steady_counter)) {
        stopped_early = true;
        stop_reason = "steady_state";
        std::cout << "Steady stop at step 1/" << requested_step << ", t = " << params.dt
                  << ", q_rel = " << stats.q_relative_change(0)
                  << ", energy_rel = " << stats.energy_relative_change(0)
                  << ", consecutive = " << steady_counter << ".\n";
    }

    for (int step = 2; step <= max_step && !stopped_early; ++step) {
        const auto step_start = std::chrono::steady_clock::now();
        StepResult next =
            qtensor_step_legendre_dirichlet(qprev, qcur, result.disc, params, &a_now, step,
                                            params.save_m_eigenvalues);
        assert_newton_converged(step, next.diag, params);
        record_step_stats(step, next, elapsed_seconds(step_start));
        stats.energy(step) = total_energy_legendre(next.q, result.disc, params.c02, params.c21,
                                                   params.c22, params.c24);
        stats.boundary_error(step) =
            boundary_error(next.q, result.disc, step * params.dt, params.anchoring);
        const int idx = step - 1;
        stats.q_relative_change(idx) = relative_change(next.q, qcur);
        stats.energy_relative_change(idx) =
            energy_relative_change(stats.energy(step), stats.energy(step - 1));
        if (params.save_qn_history) {
            write_qn_step_mat_v5(qn_step_filename(qn_history_dir, step, history_digits), next.q,
                                 step, step * params.dt);
        }
        if (params.save_m_eigenvalues) {
            write_m_eigenvalue_step_csv(
                m_eigenvalue_step_filename(m_eigenvalue_dir, step, m_eigenvalue_digits),
                next.M_eigenvalues, step, step * params.dt);
        }
        print_step(step, next);
        qprev = qcur;
        qcur = next.q;
        a_now = next.a_now;
        actual_step = step;
        if (update_steady_stop(step, stats.q_relative_change(idx),
                               stats.energy_relative_change(idx), params, steady_counter)) {
            stopped_early = true;
            stop_reason = "steady_state";
            std::cout << "Steady stop at step " << step << "/" << requested_step
                      << ", t = " << step * params.dt
                      << ", q_rel = " << stats.q_relative_change(idx)
                      << ", energy_rel = " << stats.energy_relative_change(idx)
                      << ", consecutive = " << steady_counter << ".\n";
        }
    }

    if (!stopped_early && actual_step < requested_step) {
        stopped_early = true;
        stop_reason = "stop_step";
        std::cout << "Stopped early at step " << actual_step << "/" << requested_step
                  << " because REFERENCE_STOP_STEP was set.\n";
    }

    shrink_stats_to_actual_steps(stats, actual_step);
    stats.completed_steps = actual_step;
    stats.requested_steps = requested_step;
    stats.stop_time = actual_step * params.dt;
    stats.stopped_early = stopped_early;
    stats.stop_reason = stop_reason;
    stats.steady_counter = steady_counter;
    stats.wall_seconds = elapsed_seconds(total_start);
    result.q_reference = qcur;
    result.stats = stats;
    if (params.save_qn_history) {
        write_qn_history_index(qn_history_dir, actual_step, history_digits, params.dt,
                               actual_step * params.dt,
                               static_cast<int>(result.q0.size()), result.disc.n,
                               requested_step);
    }
    if (params.save_m_eigenvalues) {
        write_m_eigenvalue_history_index(m_eigenvalue_dir, actual_step, m_eigenvalue_digits,
                                         params.dt, actual_step * params.dt,
                                         result.disc.n * result.disc.n, result.disc.n,
                                         requested_step);
    }
    return result;
}

}  // namespace qtensor
