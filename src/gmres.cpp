#include "be2/gmres.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace be2 {
namespace {

int matlab_outer_limit(int n, const MatlabGmresOptions& opts) {
    if (opts.restart.has_value()) {
        return std::max(0, opts.maxit);
    }
    return std::max(0, std::min(opts.maxit, n));
}

int matlab_restart_length(int n, const MatlabGmresOptions& opts) {
    if (opts.restart.has_value()) {
        return std::max(1, std::min(*opts.restart, n));
    }
    return std::max(1, std::min(opts.maxit, n));
}

}  // namespace

MatlabGmresResult matlab_gmres(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& apply,
    const Eigen::VectorXd& b,
    const MatlabGmresOptions& opts,
    const Eigen::VectorXd& x0) {
    const int n = static_cast<int>(b.size());
    if (n == 0) {
        throw std::invalid_argument("matlab_gmres: b must be nonempty");
    }
    if (opts.maxit < 0) {
        throw std::invalid_argument("matlab_gmres: maxit must be nonnegative");
    }
    if (opts.tol < 0.0) {
        throw std::invalid_argument("matlab_gmres: tol must be nonnegative");
    }

    Eigen::VectorXd x = x0.size() == n ? x0 : Eigen::VectorXd::Zero(n);
    Eigen::VectorXd r = b - apply(x);
    const double normb = b.norm();
    const double denom = std::max(normb, std::numeric_limits<double>::epsilon());
    double beta = r.norm();

    MatlabGmresInfo info;
    info.resvec.push_back(beta);
    info.relres = beta / denom;
    if (info.relres <= opts.tol) {
        info.flag = 0;
        info.iter = {0, 0};
        return {x, info};
    }

    const int restart = matlab_restart_length(n, opts);
    const int outer_limit = matlab_outer_limit(n, opts);
    double best_res = beta;
    Eigen::VectorXd best_x = x;

    for (int outer = 1; outer <= outer_limit; ++outer) {
        Eigen::MatrixXd V = Eigen::MatrixXd::Zero(n, restart + 1);
        Eigen::MatrixXd H = Eigen::MatrixXd::Zero(restart + 1, restart);
        V.col(0) = r / beta;

        int inner_done = 0;
        for (int j = 0; j < restart; ++j) {
            Eigen::VectorXd w = apply(V.col(j));
            for (int i = 0; i <= j; ++i) {
                H(i, j) = V.col(i).dot(w);
                w -= H(i, j) * V.col(i);
            }
            H(j + 1, j) = w.norm();
            if (H(j + 1, j) != 0.0) {
                V.col(j + 1) = w / H(j + 1, j);
            }

            Eigen::VectorXd e1 = Eigen::VectorXd::Zero(j + 2);
            e1(0) = beta;
            const Eigen::MatrixXd Hsmall = H.block(0, 0, j + 2, j + 1);
            const Eigen::VectorXd y = Hsmall.colPivHouseholderQr().solve(e1);
            const Eigen::VectorXd residual = e1 - Hsmall * y;
            const double residual_norm = residual.norm();
            info.resvec.push_back(residual_norm);
            inner_done = j + 1;
            info.total_inner_iterations += 1;
            info.relres = residual_norm / denom;
            info.iter = {outer, inner_done};

            const Eigen::VectorXd candidate = x + V.block(0, 0, n, j + 1) * y;
            if (residual_norm < best_res) {
                best_res = residual_norm;
                best_x = candidate;
            }

            if (info.relres <= opts.tol) {
                x = candidate;
                info.flag = 0;
                const Eigen::VectorXd true_r = b - apply(x);
                info.relres = true_r.norm() / denom;
                if (!info.resvec.empty()) {
                    info.resvec.back() = true_r.norm();
                }
                return {x, info};
            }

            if (H(j + 1, j) == 0.0) {
                x = candidate;
                const Eigen::VectorXd true_r = b - apply(x);
                info.relres = true_r.norm() / denom;
                if (info.relres <= opts.tol) {
                    info.flag = 0;
                    info.resvec.back() = true_r.norm();
                } else {
                    info.flag = 4;
                }
                return {x, info};
            }
        }

        Eigen::VectorXd e1 = Eigen::VectorXd::Zero(inner_done + 1);
        e1(0) = beta;
        const Eigen::MatrixXd Hsmall = H.block(0, 0, inner_done + 1, inner_done);
        const Eigen::VectorXd y = Hsmall.colPivHouseholderQr().solve(e1);
        x += V.block(0, 0, n, inner_done) * y;
        r = b - apply(x);
        beta = r.norm();
        info.relres = beta / denom;
        if (!info.resvec.empty()) {
            info.resvec.back() = beta;
        }
        if (info.relres <= opts.tol) {
            info.flag = 0;
            return {x, info};
        }
        if (opts.stagnation_tol > 0.0 && std::abs(best_res - beta) <= opts.stagnation_tol) {
            info.flag = 3;
            return {x, info};
        }
    }

    const Eigen::VectorXd true_r = b - apply(x);
    const double true_norm = true_r.norm();
    info.relres = true_norm / denom;
    if (true_norm > best_res && best_x.size() == n) {
        x = best_x;
        info.relres = (b - apply(x)).norm() / denom;
    }
    info.flag = info.relres <= opts.tol ? 0 : 1;
    return {x, info};
}

MatlabGmresResult matlab_gmres_dense(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    const MatlabGmresOptions& opts,
    const Eigen::VectorXd& x0) {
    if (A.rows() != b.size() || A.cols() != b.size()) {
        throw std::invalid_argument("matlab_gmres_dense: A must be square and match b");
    }
    return matlab_gmres([&A](const Eigen::VectorXd& x) { return A * x; }, b, opts, x0);
}

}  // namespace be2

