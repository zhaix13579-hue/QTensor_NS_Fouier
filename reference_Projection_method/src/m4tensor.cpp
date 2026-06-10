#include "m4tensor.hpp"
#include "optimize.hpp"
#include "legendre_utils.hpp"
#include "quasi.hpp"

#include <cmath>
#include <iostream>

namespace qtensor {
namespace detail {

ClosureMatrices make_closure_matrices() {
    ClosureMatrices m;
    m.X1.setZero();
    m.X2.setZero();
    m.X3.setZero();
    m.X4.setZero();
    m.X5.setZero();
    m.X6.setZero();

    m.X1.diagonal() << -9.0, -3.0, -12.0, -12.0, -12.0;
    m.X2.diagonal() << -1.5, 0.5, -1.0, -1.0, 2.0;
    m.X3(0, 1) = 1.5;
    m.X3(1, 0) = 1.5;
    m.X3(2, 2) = -3.0;
    m.X3(3, 3) = 3.0;
    m.X3(4, 4) = 0.0;
    m.X4.diagonal() << 18.0 / 35.0, 1.0 / 35.0, -16.0 / 35.0,
        -16.0 / 35.0, 4.0 / 35.0;
    m.X5(0, 0) = 27.0 / 140.0;
    m.X5(0, 1) = -3.0 / 28.0;
    m.X5(1, 0) = -3.0 / 28.0;
    m.X5(1, 1) = 19.0 / 140.0;
    m.X5(2, 2) = -16.0 / 35.0;
    m.X5(3, 3) = 4.0 / 35.0;
    m.X5(4, 4) = -16.0 / 35.0;
    m.X6(0, 0) = -9.0 / 35.0;
    m.X6(0, 1) = 3.0 / 28.0;
    m.X6(1, 0) = 3.0 / 28.0;
    m.X6(1, 1) = -1.0 / 70.0;
    m.X6(2, 2) = 18.0 / 35.0;
    m.X6(3, 3) = -2.0 / 35.0;
    m.X6(4, 4) = -2.0 / 35.0;

    return m;
}

const ClosureMatrices& closure_matrices() {
    static const ClosureMatrices matrices = make_closure_matrices();
    return matrices;
}

}  // namespace detail
namespace {

// 从特征值计算闭包参数初值 a0
Eigen::Vector3d default_a0(const Eigen::Vector3d& lambda) {
    double theta_1 = 1.0 / 3.0 + lambda(0);
    double theta_2 = 1.0 / 3.0 + lambda(1);
    double theta_3 = 1.0 / 3.0 + lambda(2);
    double min_theta = std::min(theta_1, std::min(theta_2, theta_3));
    return Eigen::Vector3d(
        theta_1 + theta_3 - min_theta,
        theta_2 + theta_3 - min_theta,
        2.0 * theta_3 - min_theta);
}

}  // namespace

M4TensorResult m4tensor_q(const Eigen::Vector3d& eigenvalues,
                          const Eigen::Matrix3d& eigenvector,
                          const std::optional<Eigen::Vector3d>& a_i,
                          int iter_time) {
    const auto& X = detail::closure_matrices();
    M4TensorResult result;
    result.M.setIdentity();
    result.M_inv.setIdentity();
    result.a_now = a_i.value_or(Eigen::Vector3d::Zero());
    result.iter = 0;
    result.line_search_steps = 0;

    Eigen::Vector3d n1 = eigenvector.col(0);
    Eigen::Vector3d n2 = eigenvector.col(1);
    Eigen::Vector3d n3 = eigenvector.col(2);

    double lambda_1 = eigenvalues(0);
    double lambda_2 = eigenvalues(1);
    double lambda_3 = eigenvalues(2);

    if (!(lambda_1 > -1.0 / 3.0 && lambda_1 < 2.0 / 3.0 &&
          lambda_2 > -1.0 / 3.0 && lambda_2 < 2.0 / 3.0 &&
          lambda_3 > -1.0 / 3.0 && lambda_3 < 2.0 / 3.0)) {
        std::cout << "特征值不在区域内 \n";
        return result;
    }

    double s = 1.5 * lambda_1;
    double beta = 0.5 * (lambda_2 - lambda_3);

    Eigen::Vector3d a0;
    if (iter_time != 1 && a_i.has_value()) {
        QuasiEntropy4Result check = quasi_entropy4(*a_i, s, beta);
        if (check.label_pd == 1) {
            a0 = *a_i;
        } else {
            a0 = default_a0(eigenvalues);
        }
    } else {
        a0 = default_a0(eigenvalues);
    }

    int max_iter = 100000;
    double tol = 1.0e-6;
    BfgsResult bfgs_result = bfgs(Eigen::Matrix3d::Identity(), a0, max_iter, tol, s, beta);
    Eigen::Vector3d a = bfgs_result.a;
    result.iter = bfgs_result.iter;
    result.line_search_steps = bfgs_result.line_search_steps;

    Eigen::Matrix<double, 5, 5> V;
    V.setZero();
    V(0, 0) = 1.5 * (n1(0) * n1(0) - 1.0 / 3.0);
    V(0, 1) = 0.5 * (n1(1) * n1(1) - n1(2) * n1(2));
    V(0, 2) = 2.0 * n1(0) * n1(1);
    V(0, 3) = 2.0 * n1(0) * n1(2);
    V(0, 4) = 2.0 * n1(1) * n1(2);

    V(1, 0) = 1.5 * (n2(0) * n2(0) - n3(0) * n3(0));
    V(1, 1) = 0.5 * (n2(1) * n2(1) - n2(2) * n2(2) - n3(1) * n3(1) + n3(2) * n3(2));
    V(1, 2) = 2.0 * (n2(0) * n2(1) - n3(0) * n3(1));
    V(1, 3) = 2.0 * (n2(0) * n2(2) - n3(0) * n3(2));
    V(1, 4) = 2.0 * (n2(1) * n2(2) - n3(1) * n3(2));

    V(2, 0) = 1.5 * n1(0) * n2(0);
    V(2, 1) = 0.5 * (n1(1) * n2(1) - n1(2) * n2(2));
    V(2, 2) = n1(0) * n2(1) + n1(1) * n2(0);
    V(2, 3) = n1(0) * n2(2) + n1(2) * n2(0);
    V(2, 4) = n1(1) * n2(2) + n1(2) * n2(1);

    V(3, 0) = 1.5 * n1(0) * n3(0);
    V(3, 1) = 0.5 * (n1(1) * n3(1) - n1(2) * n3(2));
    V(3, 2) = n1(0) * n3(1) + n1(1) * n3(0);
    V(3, 3) = n1(0) * n3(2) + n1(2) * n3(0);
    V(3, 4) = n1(1) * n3(2) + n1(2) * n3(1);

    V(4, 0) = 1.5 * n2(0) * n3(0);
    V(4, 1) = 0.5 * (n2(1) * n3(1) - n2(2) * n3(2));
    V(4, 2) = n2(0) * n3(1) + n2(1) * n3(0);
    V(4, 3) = n2(0) * n3(2) + n2(2) * n3(0);
    V(4, 4) = n2(1) * n3(2) + n2(2) * n3(1);

    Eigen::Matrix<double, 5, 5> P = a(0) * X.X4 + a(1) * X.X5 + a(2) * X.X6;
    Eigen::Matrix<double, 5, 5> core =
        -2.0 / 15.0 * X.X1 - 4.0 / 7.0 * (s * X.X2 + beta * X.X3) - 4.0 * P;
    result.M = V.transpose() * core * V;
    // 对于结构良好的 5x5 矩阵，partialPivLu 比 fullPivLu 快约 2 倍
    result.M_inv = result.M.partialPivLu().inverse();
    result.a_now = a;

    return result;
}

}  // namespace qtensor
