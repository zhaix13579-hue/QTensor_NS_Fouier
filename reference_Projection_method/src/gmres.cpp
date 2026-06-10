#include "gmres.hpp"

#include <vector>

namespace qtensor {
namespace detail {

GmresResult gmres_left_preconditioned(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& A,
    const Eigen::VectorXd& b,
    double tol,
    int maxit,
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& preconditioner,
    int restart) {
    const int n = static_cast<int>(b.size());
    if (maxit <= 0) {
        maxit = n;
    }
    if (restart <= 0 || restart > n) {
        restart = n;
    }
    restart = std::min(restart, maxit);

    auto Atilde = [&](const Eigen::VectorXd& v) { return preconditioner(A(v)); };
    Eigen::VectorXd btilde = preconditioner(b);
    const double normb = btilde.norm();

    GmresResult result;
    result.x = Eigen::VectorXd::Zero(n);
    if (normb == 0.0) {
        result.flag = 0;
        result.relres = 0.0;
        return result;
    }
    Eigen::VectorXd r = btilde;
    double beta = r.norm();
    result.relres = beta / normb;
    if (result.relres <= tol) {
        result.flag = 0;
        return result;
    }

    // 预分配 Krylov 基底向量容器
    std::vector<Eigen::VectorXd> V;
    V.reserve(static_cast<std::size_t>(restart + 1));

    // 预分配 Hessenberg 矩阵到最终大小，避免在内部循环中反复 resize
    Eigen::MatrixXd H(restart + 1, restart);

    // 预分配求解临时向量，避免在内部循环中反复分配
    Eigen::VectorXd gj(restart + 1);
    Eigen::VectorXd y(restart);
    Eigen::VectorXd residual_vec(restart + 1);
    Eigen::VectorXd x_candidate(n);

    int total_iter = 0;
    int last_inner_iter = 0;
    while (total_iter < maxit) {
        const int m = std::min(restart, maxit - total_iter);
        V.clear();
        V.push_back(r / beta);
        H.setZero();

        x_candidate = result.x;
        bool converged = false;
        int used_inner = 0;
        for (int j = 0; j < m; ++j) {
            // Arnoldi 正交化
            Eigen::VectorXd z = Atilde(V[static_cast<std::size_t>(j)]);
            for (int i = 0; i <= j; ++i) {
                H(i, j) = V[static_cast<std::size_t>(i)].dot(z);
                z -= H(i, j) * V[static_cast<std::size_t>(i)];
            }
            // 第二轮正交化回扫
            for (int i = 0; i <= j; ++i) {
                const double correction = V[static_cast<std::size_t>(i)].dot(z);
                H(i, j) += correction;
                z -= correction * V[static_cast<std::size_t>(i)];
            }
            H(j + 1, j) = z.norm();
            if (H(j + 1, j) > 1.0e-14) {
                V.push_back(z / H(j + 1, j));
            } else {
                V.push_back(Eigen::VectorXd::Zero(n));
            }

            // 在当前 Hessenberg 子矩阵上求解最小二乘
            gj.head(j + 2).setZero();
            gj(0) = beta;
            // 使用左上角 (j+2)×(j+1) 子块
            Eigen::MatrixXd Hj = H.topLeftCorner(j + 2, j + 1);
            y.head(j + 1) = Hj.colPivHouseholderQr().solve(gj.head(j + 2));
            residual_vec.head(j + 2) = gj.head(j + 2) - Hj * y.head(j + 1);

            // 增量更新 x_candidate，避免重复分配 krylov_update
            x_candidate = result.x;
            for (int i = 0; i <= j; ++i) {
                x_candidate.noalias() += y(i) * V[static_cast<std::size_t>(i)];
            }

            result.relres = residual_vec.head(j + 2).norm() / normb;
            ++total_iter;
            used_inner = j + 1;
            if (result.relres <= tol) {
                converged = true;
                break;
            }
            if (H(j + 1, j) <= 1.0e-14) {
                break;
            }
        }

        result.x = x_candidate;
        last_inner_iter = used_inner;
        result.iter = last_inner_iter;
        result.total_iter = total_iter;
        if (converged) {
            result.flag = 0;
            return result;
        }
        if (used_inner == 0) {
            break;
        }

        r = btilde - Atilde(result.x);
        beta = r.norm();
        result.relres = beta / normb;
        if (result.relres <= tol) {
            result.flag = 0;
            return result;
        }
    }

    result.flag = 1;
    result.iter = last_inner_iter;
    result.total_iter = total_iter;
    return result;
}

}  // namespace detail
}  // namespace qtensor
