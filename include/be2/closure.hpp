#pragma once

#include <Eigen/Dense>

#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace be2 {

using Vec3 = Eigen::Matrix<double, 3, 1>;
using Vec5 = Eigen::Matrix<double, 5, 1>;
using Mat3 = Eigen::Matrix<double, 3, 3>;
using Mat5 = Eigen::Matrix<double, 5, 5>;

struct ClosureBasis {
    Mat5 X1;
    Mat5 X2;
    Mat5 X3;
    Mat5 X4;
    Mat5 X5;
    Mat5 X6;
};

struct QuasiEntropyResult {
    double xi = 0.0;
    Vec3 grad = Vec3::Zero();
    bool positive_definite = false;
};

struct ClosureBfgsOptions {
    std::string closure_mode = "production";
    double tol = 1.0e-6;
    int max_iteration = 100;
    Mat3 initial_inverse_hessian = Mat3::Identity();
    double wolfe_rho = 0.05;
    double wolfe_sigma = 0.9;
    double initial_alpha_upper = 2.0;
    int line_search_max_iter = 100;
    double line_search_derivative_tol = 1.0e-12;
    double min_domain_alpha = 1.0e-6;
    double interpolation_stall_tol = 1.0e-3;
    double reset_y_norm_tol = 1.0e-10;
    double reset_ys_tol = 1.0e-10;
    double descent_tol = 1.0e-14;
};

struct LineSearchInfo {
    int iterations = 0;
    int domain_halving_count = 0;
    int three_point_cubic_count = 0;
    int two_point_cubic_count = 0;
    int protective_fallback_count = 0;
    bool wolfe_satisfied = false;
    bool failure = false;
    std::string reason = "not_started";
    double phi0 = std::numeric_limits<double>::quiet_NaN();
    double dif0 = std::numeric_limits<double>::quiet_NaN();
    double final_alpha = std::numeric_limits<double>::quiet_NaN();
};

struct BfgsInfo {
    int iter = 0;
    int max_iteration = 0;
    double tol = 0.0;
    double grad_norm_initial = std::numeric_limits<double>::quiet_NaN();
    double grad_norm_final = std::numeric_limits<double>::quiet_NaN();
    double objective_initial = std::numeric_limits<double>::quiet_NaN();
    double objective_final = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> objective_history;
    int line_search_iterations = 0;
    std::vector<double> accepted_alpha_history;
    std::vector<double> grad_norm_history;
    int reset_count = 0;
    int invalid_direction_count = 0;
    bool line_search_failure = false;
    bool initial_valid = false;
    bool final_valid = false;
    std::string reason = "not_started";
    std::string status = "not_started";
    bool success = false;
    Vec3 a0 = Vec3::Zero();
    std::vector<LineSearchInfo> line_search_info;
};

struct ClosureBlocks {
    Mat5 M = Mat5::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat5 M_inv = Mat5::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat5 m4P = Mat5::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat5 Q4 = Mat5::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat5 B = Mat5::Constant(std::numeric_limits<double>::quiet_NaN());
};

struct ClosureGeometry {
    Mat5 V = Mat5::Zero();
    double s = std::numeric_limits<double>::quiet_NaN();
    double b = std::numeric_limits<double>::quiet_NaN();
    Vec3 lambda = Vec3::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat3 eigenvectors = Mat3::Constant(std::numeric_limits<double>::quiet_NaN());
};

struct ClosureSolveInfo {
    std::string status = "not_started";
    std::string failure_reason;
    bool q_admissible = false;
    double distance_to_lower = std::numeric_limits<double>::quiet_NaN();
    double distance_to_upper = std::numeric_limits<double>::quiet_NaN();
    Vec3 lambda = Vec3::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat3 eigenvectors = Mat3::Constant(std::numeric_limits<double>::quiet_NaN());
    BfgsInfo bfgs;
};

struct ClosurePoint {
    Vec3 a = Vec3::Constant(std::numeric_limits<double>::quiet_NaN());
    ClosureBlocks blocks;
    Vec3 eigenvalues = Vec3::Constant(std::numeric_limits<double>::quiet_NaN());
    Mat3 eigenvectors = Mat3::Constant(std::numeric_limits<double>::quiet_NaN());
    bool q_admissible = false;
    double distance_to_lower = std::numeric_limits<double>::quiet_NaN();
    double distance_to_upper = std::numeric_limits<double>::quiet_NaN();
    double s = std::numeric_limits<double>::quiet_NaN();
    double b = std::numeric_limits<double>::quiet_NaN();
    double objective_value = std::numeric_limits<double>::quiet_NaN();
    double grad_norm = std::numeric_limits<double>::quiet_NaN();
};

ClosureBasis closure_basis_matrices();
Mat3 q5_to_Qmat(const Vec5& q);
Vec5 Qmat_to_q5(const Mat3& Q);
QuasiEntropyResult quasi_entropy4(const Vec3& a, double s, double b);

std::pair<double, LineSearchInfo> closure_line_search_wolfe(
    const std::function<double(double)>& phi,
    const std::function<double(double)>& dif,
    const std::function<bool(double)>& mark,
    const ClosureBfgsOptions& opts = ClosureBfgsOptions());

std::pair<Vec3, BfgsInfo> closure_bfgs_linesearch_solver(
    const Vec3& a0,
    double s,
    double b,
    const ClosureBfgsOptions& opts = ClosureBfgsOptions());

double legacy_line_search_reference(
    const std::function<double(double)>& phi,
    const std::function<double(double)>& dif,
    const std::function<bool(double)>& mark);

std::pair<Vec3, int> legacy_bfgs_reference(
    const Mat3& initial_inverse_hessian,
    const Vec3& a0,
    int max_iteration,
    double tol,
    double s,
    double b);

Vec3 initial_closure_a(const Vec3& lambda);

std::pair<ClosureBlocks, ClosureGeometry> closure_build_blocks_from_solution(
    const Vec3& a,
    const Vec3& eigenvalues,
    const Mat3& eigenvectors);

std::pair<ClosurePoint, ClosureSolveInfo> closure_solve_from_q(
    const Mat3& Q,
    const ClosureBfgsOptions& opts = ClosureBfgsOptions());

std::pair<ClosurePoint, ClosureSolveInfo> closure_solve_from_q5(
    const Vec5& q,
    const ClosureBfgsOptions& opts = ClosureBfgsOptions());

}  // namespace be2
