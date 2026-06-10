#pragma once

#include <Eigen/Dense>
#include <functional>
#include <limits>

namespace qtensor {
namespace detail {

// 左预条件 GMRES 求解结果。
struct GmresResult {
    Eigen::VectorXd x;
    int flag = 1;
    double relres = std::numeric_limits<double>::infinity();
    int iter = 0;
    int total_iter = 0;
};

// 左预条件 GMRES 求解器。
// 复刻 MATLAB gmres 的行为：求解 P*A*x = P*b，残差按 norm(P*b) 归一化。
GmresResult gmres_left_preconditioned(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& A,
    const Eigen::VectorXd& b,
    double tol,
    int maxit,
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& preconditioner,
    int restart);

}  // namespace detail
}  // namespace qtensor
