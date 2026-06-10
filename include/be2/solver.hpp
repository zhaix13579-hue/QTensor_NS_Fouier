#pragma once

#include "be2/gmres.hpp"
#include "be2/jvp.hpp"

#include <string>
#include <limits>
#include <vector>

namespace be2 {

struct NewtonOptions {
    MatlabGmresOptions gmres;
    double newton_min_alpha = 1.0e-12;
    int newton_max_line_search = 50;
    double newton_armijo_c = 1.0e-4;
    bool newton_require_residual_decrease = true;
    int newton_smoke_max_iter = 6;
    double newton_smoke_res_tol = 1.0e-10;
    bool newton_smoke_require_monotone = true;
    double newton_smoke_min_reduction = 0.0;
    double initial_guess_theta = 0.0;
    double admissibility_margin = 1.0e-10;
    int picard_max_line_search = 50;
    double picard_min_alpha = 1.0e-12;
};

struct LinearSolveInfo {
    MatlabGmresInfo gmres;
    double initial_linear_residual_norm = 0.0;
    double final_linear_residual_norm = 0.0;
    double linear_residual_reduction_ratio = 0.0;
    double deltaU_norm = 0.0;
    bool used_analytic_jvp = true;
};

struct NewtonLineSearchInfo {
    bool accepted = false;
    double alpha = 0.0;
    int num_backtracks = 0;
    std::string reason;
    double base_residual_norm = 0.0;
    double trial_residual_norm = std::numeric_limits<double>::quiet_NaN();
    QfieldAdmissibilityInfo q_info;
    std::vector<double> alpha_history;
    std::vector<double> trial_residual_norm_history;
    std::vector<bool> q_admissible_history;
};

struct NewtonProposalInfo {
    LinearSolveInfo lin_info;
    NewtonLineSearchInfo ls_info;
    double base_residual_norm = 0.0;
    double trial_residual_norm = 0.0;
    double residual_reduction_ratio = 0.0;
    bool accepted = false;
    double deltaU_norm = 0.0;
    double alpha = 0.0;
    bool used_analytic_jvp = true;
    double operator_R_base_norm = 0.0;
    double linear_residual_reduction_ratio = 0.0;
    int projection_count = 0;
    double max_projection_correction = 0.0;
};

struct NewtonSolveInfo {
    bool converged = false;
    int iterations = 0;
    std::string reason;
    double initial_residual_norm = 0.0;
    double final_residual_norm = 0.0;
    double residual_reduction_ratio = 0.0;
    std::vector<double> residual_norms;
    std::vector<double> alpha_history;
    std::vector<int> gmres_flags;
    std::vector<double> gmres_relres;
    std::vector<int> gmres_iters;
    std::vector<double> q_min_lambda_history;
    std::vector<double> q_max_lambda_history;
    std::vector<double> q_min_distance_to_lower_history;
    std::vector<double> q_min_distance_to_upper_history;
    std::vector<int> q_num_violations_history;
    bool used_analytic_jvp = true;
};

struct StepState {
    Field q_prev;
    Field q_cur;
    Field v_prev;
    Field v_cur;
    Field p_cur;
    Field v_tilde_new;
};

struct StepInfo {
    NewtonSolveInfo solve_info;
    VelocityProjectionInfo proj_info;
    double initial_residual_norm = 0.0;
    double final_residual_norm = 0.0;
    double residual_reduction_ratio = 0.0;
    double div_before_projection = 0.0;
    double div_after_projection = 0.0;
    double div_reduction_ratio = 0.0;
    double pressure_mean = 0.0;
    QfieldAdmissibilityInfo q_margin;
    bool q_admissible = false;
    bool used_analytic_jvp = true;
    bool step_accepted = false;
    std::string reason;
};

std::vector<double> initial_guess_second_order(
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const PeriodicOps& ops,
    const NewtonOptions& opts = NewtonOptions());

std::pair<Eigen::VectorXd, LinearSolveInfo> gmres_solve_jvp_correction(
    const JvpOperator& op,
    const Eigen::VectorXd& R_base,
    const NewtonOptions& opts = NewtonOptions());

std::tuple<std::vector<double>, double, NewtonLineSearchInfo> line_search_newton_proposal(
    const std::vector<double>& U_base,
    const std::vector<double>& deltaU,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& ropts = ResidualOptions(),
    const NewtonOptions& nopts = NewtonOptions());

std::pair<std::vector<double>, NewtonProposalInfo> newton_proposal_once(
    const std::vector<double>& U_base,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& ropts = ResidualOptions(),
    const NewtonOptions& nopts = NewtonOptions());

std::pair<std::vector<double>, NewtonSolveInfo> newton_smoke_solve(
    const std::vector<double>& U0,
    const Field& q_cur,
    const Field& q_prev,
    const Field& v_cur,
    const Field& v_prev,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& ropts = ResidualOptions(),
    const NewtonOptions& nopts = NewtonOptions());

std::pair<StepState, StepInfo> step2_newton_smoke(
    const Field& q_prev,
    const Field& q_cur,
    const Field& v_prev,
    const Field& v_cur,
    const Field& p_cur,
    const PeriodicOps& ops,
    const PeriodicParams& params = PeriodicParams(),
    const ResidualOptions& ropts = ResidualOptions(),
    const NewtonOptions& nopts = NewtonOptions());

}  // namespace be2
