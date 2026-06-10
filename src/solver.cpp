#include "be2/solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace be2 {
namespace {

void validate_qfield5(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 5) {
        throw std::invalid_argument(label);
    }
}

void validate_vfield3(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 3) {
        throw std::invalid_argument(label);
    }
}

void validate_scalar(const Field& f, const PeriodicOps& ops, const char* label) {
    if (f.ny != ops.ny || f.nx != ops.nx || f.components != 1) {
        throw std::invalid_argument(label);
    }
}

double norm2(const std::vector<double>& x) {
    double sum = 0.0;
    for (double v : x) {
        sum += v * v;
    }
    return std::sqrt(sum);
}

double norm2(const Eigen::VectorXd& x) {
    return x.norm();
}

double norm2_field(const Field& f, int component = -1) {
    double sum = 0.0;
    if (component >= 0) {
        for (int p = 0; p < f.points(); ++p) {
            const double v = f.at_point(p, component);
            sum += v * v;
        }
    } else {
        for (double v : f.data) {
            sum += v * v;
        }
    }
    return std::sqrt(sum);
}

double mean_scalar(const Field& f) {
    double sum = 0.0;
    for (int p = 0; p < f.points(); ++p) {
        sum += f.at_point(p, 0);
    }
    return sum / static_cast<double>(f.points());
}

std::vector<double> eigen_to_vector(const Eigen::VectorXd& x) {
    std::vector<double> out(static_cast<size_t>(x.size()), 0.0);
    for (int i = 0; i < x.size(); ++i) {
        out[static_cast<size_t>(i)] = x(i);
    }
    return out;
}

int iteration_count(const std::pair<int, int>& iter) {
    return iter.first + iter.second;
}

double relative_residual(double res_norm, const std::vector<double>& U) {
    return res_norm / std::max(1.0, norm2(U));
}

bool residual_decrease_ok(double trial_norm, double base_norm, double alpha, const NewtonOptions& opts) {
    if (!opts.newton_require_residual_decrease) {
        return true;
    }
    if (opts.newton_armijo_c > 0.0) {
        const double target = std::max(0.0, 1.0 - opts.newton_armijo_c * alpha) * base_norm;
        return trial_norm <= target;
    }
    return trial_norm < base_norm;
}

bool passes_smoke_decrease(double trial_norm, double current_norm, const NewtonOptions& opts) {
    const double required_drop = std::max(0.0, opts.newton_smoke_min_reduction);
    return trial_norm <= (1.0 - required_drop) * current_norm;
}

void validate_state_inputs(
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const char* label) {
    validate_qfield5(q_cur, ops, label);
    validate_qfield5(q_prev, ops, label);
    validate_vfield3(v_cur, ops, label);
    validate_vfield3(v_prev, ops, label);
    validate_scalar(p_cur, ops, label);
}

}  // namespace

std::vector<double> initial_guess_second_order(
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const PeriodicOps& ops,
    const NewtonOptions& opts) {
    validate_qfield5(q_cur, ops, "initial_guess_second_order: q_cur mismatch");
    validate_qfield5(q_prev, ops, "initial_guess_second_order: q_prev mismatch");
    validate_vfield3(v_cur, ops, "initial_guess_second_order: v_cur mismatch");
    validate_vfield3(v_prev, ops, "initial_guess_second_order: v_prev mismatch");
    Field q_prop = make_qfield(q_cur.ny, q_cur.nx);
    Field v_guess = make_vfield(v_cur.ny, v_cur.nx);
    for (int p = 0; p < q_cur.points(); ++p) {
        for (int c = 0; c < 5; ++c) {
            q_prop.at_point(p, c) = q_cur.at_point(p, c) +
                                    opts.initial_guess_theta *
                                        (q_cur.at_point(p, c) - q_prev.at_point(p, c));
        }
        for (int c = 0; c < 3; ++c) {
            v_guess.at_point(p, c) = v_cur.at_point(p, c) +
                                     opts.initial_guess_theta *
                                         (v_cur.at_point(p, c) - v_prev.at_point(p, c));
        }
    }

    Field q_guess = q_prop;
    double alpha = 1.0;
    bool accepted = false;
    for (int k = 0; k < opts.picard_max_line_search; ++k) {
        for (int p = 0; p < q_cur.points(); ++p) {
            for (int c = 0; c < 5; ++c) {
                q_guess.at_point(p, c) = q_cur.at_point(p, c) +
                                         alpha * (q_prop.at_point(p, c) - q_cur.at_point(p, c));
            }
        }
        if (is_qfield_admissible(q_guess, opts.admissibility_margin)) {
            accepted = true;
            break;
        }
        alpha *= 0.5;
        if (alpha < opts.picard_min_alpha) {
            break;
        }
    }
    if (!accepted) {
        throw std::runtime_error("initial_guess_second_order: could not find admissible q guess");
    }
    return pack_unknown_qv(q_guess, v_guess);
}

std::pair<Eigen::VectorXd, LinearSolveInfo> gmres_solve_jvp_correction(
    const JvpOperator& op,
    const Eigen::VectorXd& R_base,
    const NewtonOptions& opts) {
    if (!op.apply || op.size <= 0 || R_base.size() != op.size) {
        throw std::invalid_argument("gmres_solve_jvp_correction: invalid operator or residual");
    }
    const Eigen::VectorXd rhs = -R_base;
    MatlabGmresResult result = matlab_gmres(op.apply, rhs, opts.gmres);
    const Eigen::VectorXd linres = op.apply(result.x) + R_base;
    LinearSolveInfo info;
    info.gmres = result.info;
    info.initial_linear_residual_norm = norm2(R_base);
    info.final_linear_residual_norm = norm2(linres);
    info.linear_residual_reduction_ratio =
        info.final_linear_residual_norm /
        std::max(info.initial_linear_residual_norm, std::numeric_limits<double>::epsilon());
    info.deltaU_norm = result.x.norm();
    info.used_analytic_jvp = true;
    return {result.x, info};
}

std::tuple<std::vector<double>, double, NewtonLineSearchInfo> line_search_newton_proposal(
    const std::vector<double>& U_base,
    const std::vector<double>& deltaU,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& ropts,
    const NewtonOptions& nopts) {
    const int expected = 8 * ops.nx * ops.ny;
    if (static_cast<int>(U_base.size()) != expected || static_cast<int>(deltaU.size()) != expected) {
        throw std::invalid_argument("line_search_newton_proposal: vector size mismatch");
    }
    validate_state_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, ops,
                          "line_search_newton_proposal: state mismatch");
    const std::vector<double> R_base = residual_coupled_second_order_periodic(
        U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts);
    const double base_norm = norm2(R_base);

    NewtonLineSearchInfo info;
    info.accepted = false;
    info.alpha = 1.0;
    info.reason = "minimum_alpha_reached";
    info.base_residual_norm = base_norm;
    std::vector<double> U_trial = U_base;

    for (int k = 0; k < nopts.newton_max_line_search; ++k) {
        std::vector<double> U_candidate(U_base.size(), 0.0);
        for (size_t i = 0; i < U_base.size(); ++i) {
            U_candidate[i] = U_base[i] + info.alpha * deltaU[i];
        }
        const auto unpacked = unpack_unknown_qv(U_candidate, ops.nx, ops.ny);
        info.q_info = qfield_admissibility_diagnostics(unpacked.first, nopts.admissibility_margin);
        info.alpha_history.push_back(info.alpha);
        info.q_admissible_history.push_back(info.q_info.ok);
        if (!info.q_info.ok) {
            info.reason = "inadmissible_q";
        } else {
            const std::vector<double> R_trial = residual_coupled_second_order_periodic(
                U_candidate, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts);
            const double trial_norm = norm2(R_trial);
            info.trial_residual_norm = trial_norm;
            info.trial_residual_norm_history.push_back(trial_norm);
            if (residual_decrease_ok(trial_norm, base_norm, info.alpha, nopts)) {
                info.accepted = true;
                info.reason = "accepted";
                U_trial = std::move(U_candidate);
                break;
            }
            info.reason = "residual_not_decreased";
        }
        info.alpha *= 0.5;
        if (info.alpha < nopts.newton_min_alpha) {
            break;
        }
    }
    info.num_backtracks = std::max(0, static_cast<int>(info.alpha_history.size()) - 1);
    if (!info.accepted) {
        info.alpha = std::max(info.alpha, 0.0);
    }
    return {U_trial, info.alpha, info};
}

std::pair<std::vector<double>, NewtonProposalInfo> newton_proposal_once(
    const std::vector<double>& U_base,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& ropts,
    const NewtonOptions& nopts) {
    validate_state_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, ops,
                          "newton_proposal_once: state mismatch");
    JvpOperator op = make_jvp_operator_periodic(U_base, q_cur, q_prev, v_cur, v_prev, p_cur, ops,
                                                params, ropts);
    auto [deltaU_eigen, lin_info] = gmres_solve_jvp_correction(op, op.R_base, nopts);
    const std::vector<double> deltaU = eigen_to_vector(deltaU_eigen);
    auto [U_trial, alpha, ls_info] = line_search_newton_proposal(
        U_base, deltaU, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts, nopts);

    double trial_norm = ls_info.trial_residual_norm;
    if (ls_info.accepted) {
        const std::vector<double> R_trial = residual_coupled_second_order_periodic(
            U_trial, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts);
        trial_norm = norm2(R_trial);
    }
    const Field qbar = compute_qbar(q_cur, q_prev);
    const ClosureField closure =
        closure_from_qbar_periodic(qbar, ClosureBfgsOptions(), ropts.epsilon_projection);

    NewtonProposalInfo info;
    info.lin_info = lin_info;
    info.ls_info = ls_info;
    info.base_residual_norm = op.R_base.norm();
    info.trial_residual_norm = trial_norm;
    info.residual_reduction_ratio =
        trial_norm / std::max(info.base_residual_norm, std::numeric_limits<double>::epsilon());
    info.accepted = ls_info.accepted;
    info.deltaU_norm = lin_info.deltaU_norm;
    info.alpha = alpha;
    info.used_analytic_jvp = lin_info.used_analytic_jvp;
    info.operator_R_base_norm = op.R_base.norm();
    info.linear_residual_reduction_ratio = lin_info.linear_residual_reduction_ratio;
    info.projection_count = closure.proj_info.projection_count;
    info.max_projection_correction = closure.proj_info.max_correction_inf;
    return {U_trial, info};
}

std::pair<std::vector<double>, NewtonSolveInfo> newton_smoke_solve(
    const std::vector<double>& U0,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& ropts,
    const NewtonOptions& nopts) {
    validate_state_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, ops,
                          "newton_smoke_solve: state mismatch");
    std::vector<double> U_current = U0;
    std::vector<double> R_current = residual_coupled_second_order_periodic(
        U_current, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts);
    double current_norm = norm2(R_current);
    auto [q_current, v_unused] = unpack_unknown_qv(U_current, ops.nx, ops.ny);
    (void)v_unused;
    QfieldAdmissibilityInfo q_info =
        qfield_admissibility_diagnostics(q_current, nopts.admissibility_margin);

    NewtonSolveInfo info;
    info.residual_norms.push_back(current_norm);
    info.q_min_lambda_history.push_back(q_info.min_lambda);
    info.q_max_lambda_history.push_back(q_info.max_lambda);
    info.q_min_distance_to_lower_history.push_back(q_info.min_distance_to_lower);
    info.q_min_distance_to_upper_history.push_back(q_info.min_distance_to_upper);
    info.q_num_violations_history.push_back(q_info.num_violations);
    info.reason = "max_iter_reached";

    if (!q_info.ok) {
        info.reason = "initial_q_inadmissible";
    } else if (relative_residual(current_norm, U_current) < nopts.newton_smoke_res_tol) {
        info.converged = true;
        info.reason = "initial_residual_tolerance";
    } else {
        for (int k = 0; k < nopts.newton_smoke_max_iter; ++k) {
            auto [U_trial, proposal] = newton_proposal_once(
                U_current, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts, nopts);
            info.alpha_history.push_back(proposal.alpha);
            info.gmres_flags.push_back(proposal.lin_info.gmres.flag);
            info.gmres_relres.push_back(proposal.lin_info.gmres.relres);
            info.gmres_iters.push_back(iteration_count(proposal.lin_info.gmres.iter));
            info.used_analytic_jvp = info.used_analytic_jvp && proposal.used_analytic_jvp;
            if (!proposal.accepted) {
                info.reason = "proposal_rejected_" + proposal.ls_info.reason;
                break;
            }

            const std::vector<double> R_trial = residual_coupled_second_order_periodic(
                U_trial, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts);
            const double trial_norm = norm2(R_trial);
            if (nopts.newton_smoke_require_monotone &&
                !passes_smoke_decrease(trial_norm, current_norm, nopts)) {
                info.reason = "smoke_monotone_check_failed";
                break;
            }

            U_current = std::move(U_trial);
            current_norm = trial_norm;
            ++info.iterations;
            auto [q_next, v_next_unused] = unpack_unknown_qv(U_current, ops.nx, ops.ny);
            (void)v_next_unused;
            q_info = qfield_admissibility_diagnostics(q_next, nopts.admissibility_margin);
            info.residual_norms.push_back(current_norm);
            info.q_min_lambda_history.push_back(q_info.min_lambda);
            info.q_max_lambda_history.push_back(q_info.max_lambda);
            info.q_min_distance_to_lower_history.push_back(q_info.min_distance_to_lower);
            info.q_min_distance_to_upper_history.push_back(q_info.min_distance_to_upper);
            info.q_num_violations_history.push_back(q_info.num_violations);
            if (!q_info.ok) {
                info.reason = "accepted_q_inadmissible";
                break;
            }
            if (relative_residual(current_norm, U_current) < nopts.newton_smoke_res_tol) {
                info.converged = true;
                info.reason = "residual_tolerance";
                break;
            }
            if (k == nopts.newton_smoke_max_iter - 1) {
                info.reason = "max_iter_reached";
            }
        }
    }

    info.initial_residual_norm = info.residual_norms.front();
    info.final_residual_norm = info.residual_norms.back();
    info.residual_reduction_ratio =
        info.final_residual_norm /
        std::max(info.initial_residual_norm, std::numeric_limits<double>::epsilon());
    return {U_current, info};
}

std::pair<StepState, StepInfo> step2_newton_smoke(
    const Field& q_prev,
    const Field& q_cur,
    const Field& v_prev,
    const Field& v_cur,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params,
    const ResidualOptions& ropts,
    const NewtonOptions& nopts) {
    validate_state_inputs(q_cur, q_prev, v_cur, v_prev, p_cur, ops,
                          "step2_newton_smoke: state mismatch");
    const std::vector<double> U0 =
        initial_guess_second_order(q_cur, q_prev, v_cur, v_prev, ops, nopts);
    auto [U_sol, solve_info] =
        newton_smoke_solve(U0, q_cur, q_prev, v_cur, v_prev, p_cur, ops, params, ropts, nopts);
    auto [q_new, v_tilde_new] = unpack_unknown_qv(U_sol, ops.nx, ops.ny);
    const Field div_before = periodic_divergence(v_tilde_new, ops);
    auto [v_new, p_new, proj_info] =
        project_velocity_second_order(v_tilde_new, p_cur, ops,
                                      ProjectionParams{params.rho_s, params.dt});
    const Field div_after = periodic_divergence(v_new, ops);
    const QfieldAdmissibilityInfo q_margin =
        qfield_admissibility_diagnostics(q_new, nopts.admissibility_margin);

    StepState state{q_cur, q_new, v_cur, v_new, p_new, v_tilde_new};
    StepInfo info;
    info.solve_info = solve_info;
    info.proj_info = proj_info;
    info.initial_residual_norm = solve_info.initial_residual_norm;
    info.final_residual_norm = solve_info.final_residual_norm;
    info.residual_reduction_ratio = solve_info.residual_reduction_ratio;
    info.div_before_projection = norm2_field(div_before);
    info.div_after_projection = norm2_field(div_after);
    info.div_reduction_ratio = info.div_after_projection / std::max(1.0, info.div_before_projection);
    info.pressure_mean = mean_scalar(p_new);
    info.q_margin = q_margin;
    info.q_admissible = q_margin.ok;
    info.used_analytic_jvp = solve_info.used_analytic_jvp;
    info.step_accepted = info.used_analytic_jvp && info.q_admissible &&
                         std::isfinite(info.final_residual_norm) &&
                         info.final_residual_norm < info.initial_residual_norm &&
                         std::isfinite(info.div_after_projection) &&
                         std::isfinite(info.pressure_mean) &&
                         std::isfinite(info.div_reduction_ratio);
    info.reason = solve_info.reason;
    return {state, info};
}

}  // namespace be2
