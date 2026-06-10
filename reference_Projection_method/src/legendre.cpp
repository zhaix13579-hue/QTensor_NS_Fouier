#include "legendre.hpp"
#include "legendre_utils.hpp"

#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace qtensor {
namespace {

// 从全局 q 向量中取出第 a 个 Q 分量在所有网格点上的值。
Eigen::MatrixXd legendre_values(int N, const Eigen::VectorXd& x) {
    Eigen::MatrixXd P = Eigen::MatrixXd::Zero(x.size(), N + 1);
    P.col(0).setOnes();
    if (N >= 1) {
        P.col(1) = x;
    }
    for (int k = 2; k <= N; ++k) {
        P.col(k) = ((2.0 * k - 1.0) * x.array() * P.col(k - 1).array() -
                    (k - 1.0) * P.col(k - 2).array()) /
                   static_cast<double>(k);
    }
    return P;
}

}  // namespace

LegendreLobattoData legendre_lobatto(int N) {
    if (N < 1) {
        throw std::invalid_argument("N must be a positive integer.");
    }

    LegendreLobattoData data;
    if (N == 1) {
        data.x.resize(2);
        data.w.resize(2);
        data.x << -1.0, 1.0;
        data.w << 1.0, 1.0;
        data.D.resize(2, 2);
        data.D << -0.5, 0.5, -0.5, 0.5;
        data.D2 = data.D * data.D;
        return data;
    }

    // Newton 迭代求 LGL 内部节点，初始值取 Chebyshev-Lobatto 节点。
    Eigen::VectorXd x(N + 1);
    for (int i = 0; i <= N; ++i) {
        x(i) = std::cos(M_PI * static_cast<double>(i) / static_cast<double>(N));
    }
    Eigen::VectorXd x_old = Eigen::VectorXd::Constant(N + 1, 2.0);

    while ((x - x_old).cwiseAbs().maxCoeff() > 10.0 * std::numeric_limits<double>::epsilon()) {
        x_old = x;
        Eigen::MatrixXd P = legendre_values(N, x);
        x = x_old -
            ((x_old.array() * P.col(N).array() - P.col(N - 1).array()) /
             (static_cast<double>(N) * (N + 1.0) * P.col(N).array()))
                .matrix();
    }

    data.x.resize(N + 1);
    for (int i = 0; i <= N; ++i) {
        data.x(i) = x(N - i);
    }

    Eigen::MatrixXd P = legendre_values(N, data.x);
    Eigen::VectorXd PN = P.col(N);
    data.w = (2.0 / (static_cast<double>(N) * (N + 1.0))) *
             PN.array().square().inverse().matrix();

    Eigen::VectorXd bary = Eigen::VectorXd::Ones(N + 1);
    for (int j = 0; j <= N; ++j) {
        double prod = 1.0;
        for (int i = 0; i <= N; ++i) {
            if (i != j) {
                prod *= data.x(j) - data.x(i);
            }
        }
        bary(j) = 1.0 / prod;
    }

    data.D = Eigen::MatrixXd::Zero(N + 1, N + 1);
    for (int i = 0; i <= N; ++i) {
        double row_sum = 0.0;
        for (int j = 0; j <= N; ++j) {
            if (i != j) {
                data.D(i, j) = bary(j) / (bary(i) * (data.x(i) - data.x(j)));
                row_sum += data.D(i, j);
            }
        }
        data.D(i, i) = -row_sum;
    }

    data.D2 = data.D * data.D;
    return data;
}

std::vector<int> legendre_dirichlet_dofs(const std::vector<int>& nodes) {
    std::vector<int> dofs;
    dofs.reserve(nodes.size() * 5);
    for (int node : nodes) {
        for (int a = 0; a < 5; ++a) {
            dofs.push_back(5 * node + a);
        }
    }
    return dofs;
}

LegendreDirichletDisc legendre_dirichlet_discretization(int N) {
    LegendreLobattoData lobatto = legendre_lobatto(N);
    const int n = N + 1;

    LegendreDirichletDisc disc;
    disc.N = N;
    disc.n = n;
    disc.ndof = 5 * n * n;
    disc.x = lobatto.x;
    disc.y = lobatto.x;
    disc.wx = lobatto.w;
    disc.wy = lobatto.w;
    disc.Dx = lobatto.D;
    disc.Dy = lobatto.D;
    disc.Dxx = lobatto.D2;
    disc.Dyy = lobatto.D2;
    disc.xx.resize(n, n);
    disc.yy.resize(n, n);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            disc.xx(i, j) = disc.x(j);
            disc.yy(i, j) = disc.x(i);
        }
    }
    disc.W2 = disc.wx * disc.wx.transpose();

    for (int k = 0; k < n * n; ++k) {
        int i = k % n;
        int j = k / n;
        bool boundary = (i == 0 || i == n - 1 || j == 0 || j == n - 1);
        if (boundary) {
            disc.boundary_nodes.push_back(k);
        } else {
            disc.interior_nodes.push_back(k);
        }
    }
    disc.boundary_dofs = legendre_dirichlet_dofs(disc.boundary_nodes);
    disc.interior_dofs = legendre_dirichlet_dofs(disc.interior_nodes);
    return disc;
}

LegendreDerivatives legendre_derivatives_q(const Eigen::VectorXd& q,
                                           const LegendreDirichletDisc& disc) {
    if (q.size() != disc.ndof) {
        throw std::invalid_argument("q has the wrong length.");
    }

    LegendreDerivatives d;
    const int n = disc.n;
    for (int a = 0; a < 5; ++a) {
        auto F = detail::component_matrix_view(q, a, n);

        Eigen::MatrixXd Fx = F * disc.Dx.transpose();
        Eigen::MatrixXd Fy = disc.Dy * F;
        Eigen::MatrixXd Fxx = F * disc.Dxx.transpose();
        Eigen::MatrixXd Fxy = disc.Dy * F * disc.Dx.transpose();
        Eigen::MatrixXd Fyy = disc.Dyy * F;

        d.qv[a] = detail::component(q, a);
        d.qx[a] = detail::matrix_to_vector(Fx);
        d.qy[a] = detail::matrix_to_vector(Fy);
        d.qxx[a] = detail::matrix_to_vector(Fxx);
        d.qxy[a] = detail::matrix_to_vector(Fxy);
        d.qyy[a] = detail::matrix_to_vector(Fyy);
    }
    return d;
}

}  // namespace qtensor
