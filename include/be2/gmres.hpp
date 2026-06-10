#pragma once

#include <Eigen/Dense>

#include <functional>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace be2 {

struct MatlabGmresOptions {
    std::optional<int> restart = std::nullopt;
    double tol = 1.0e-6;
    int maxit = 30;
    double stagnation_tol = 0.0;
};

struct MatlabGmresInfo {
    int flag = 1;
    double relres = std::numeric_limits<double>::quiet_NaN();
    std::pair<int, int> iter = {0, 0};
    std::vector<double> resvec;
    int total_inner_iterations = 0;
};

struct MatlabGmresResult {
    Eigen::VectorXd x;
    MatlabGmresInfo info;
};

MatlabGmresResult matlab_gmres(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& apply,
    const Eigen::VectorXd& b,
    const MatlabGmresOptions& opts = MatlabGmresOptions(),
    const Eigen::VectorXd& x0 = Eigen::VectorXd());

MatlabGmresResult matlab_gmres_dense(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    const MatlabGmresOptions& opts = MatlabGmresOptions(),
    const Eigen::VectorXd& x0 = Eigen::VectorXd());

}  // namespace be2
