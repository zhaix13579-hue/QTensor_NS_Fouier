#include "quadrature.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace qtensor {
namespace {

// 把系数向量左侧补零到指定长度。
// 这里用于把低阶 Legendre 多项式系数对齐到高阶长度，方便做逐项减法。
std::vector<double> pad_left(const std::vector<double>& c, int n) {
    std::vector<double> out(static_cast<std::size_t>(n), 0.0);
    const int offset = n - static_cast<int>(c.size());
    for (int i = 0; i < static_cast<int>(c.size()); ++i) {
        out[static_cast<std::size_t>(offset + i)] = c[static_cast<std::size_t>(i)];
    }
    return out;
}

// 用三项递推生成 P_n 的降幂系数。
// 这比直接调用符号系统更轻，也更适合在 C++ 里做数值根求解。
std::vector<double> legendre_coeff_desc(int n) {
    if (n == 0) {
        return {1.0};
    }
    if (n == 1) {
        return {1.0, 0.0};
    }

    std::vector<double> Pkm1 = {1.0};
    std::vector<double> Pk = {1.0, 0.0};
    for (int k = 1; k <= n - 1; ++k) {
        std::vector<double> xPk = Pk;
        xPk.push_back(0.0);
        std::vector<double> Pkm1_pad = pad_left(Pkm1, static_cast<int>(xPk.size()));
        std::vector<double> Pkp1(xPk.size(), 0.0);
        for (int i = 0; i < static_cast<int>(xPk.size()); ++i) {
            Pkp1[static_cast<std::size_t>(i)] =
                ((2.0 * k + 1.0) * xPk[static_cast<std::size_t>(i)] -
                 k * Pkm1_pad[static_cast<std::size_t>(i)]) /
                (k + 1.0);
        }
        Pkm1 = Pk;
        Pk = Pkp1;
    }
    return Pk;
}

// 通过伴随矩阵特征值近似多项式实根。
// 这里只保留虚部足够小的根，因为右 Gauss-Radau 规则需要的节点应是实数。
std::vector<double> roots_real_companion(const std::vector<double>& coeff_desc) {
    int first = 0;
    while (first < static_cast<int>(coeff_desc.size()) &&
           std::abs(coeff_desc[static_cast<std::size_t>(first)]) < 1.0e-14) {
        ++first;
    }
    if (first >= static_cast<int>(coeff_desc.size()) - 1) {
        return {};
    }

    const int degree = static_cast<int>(coeff_desc.size()) - first - 1;
    const double lead = coeff_desc[static_cast<std::size_t>(first)];
    Eigen::MatrixXd C = Eigen::MatrixXd::Zero(degree, degree);
    for (int j = 0; j < degree; ++j) {
        C(0, j) = -coeff_desc[static_cast<std::size_t>(first + 1 + j)] / lead;
    }
    for (int i = 1; i < degree; ++i) {
        C(i, i - 1) = 1.0;
    }

    Eigen::EigenSolver<Eigen::MatrixXd> solver(C, false);
    std::vector<double> roots;
    roots.reserve(static_cast<std::size_t>(degree));
    for (int i = 0; i < degree; ++i) {
        std::complex<double> z = solver.eigenvalues()(i);
        if (std::abs(z.imag()) < 1.0e-10) {
            roots.push_back(z.real());
        }
    }
    std::sort(roots.begin(), roots.end());
    return roots;
}

// 对给定节点集，积分每个 Lagrange 基函数，得到参考区间 [-1,1] 上的权重。
// 这样可避免把 Radau 权重写死成脆弱的闭式公式。
std::vector<double> polynomial_from_roots(const std::vector<double>& roots) {
    std::vector<double> coeff = {1.0};
    for (double r : roots) {
        std::vector<double> next(coeff.size() + 1, 0.0);
        for (int i = 0; i < static_cast<int>(coeff.size()); ++i) {
            next[static_cast<std::size_t>(i)] += coeff[static_cast<std::size_t>(i)];
            next[static_cast<std::size_t>(i + 1)] -= r * coeff[static_cast<std::size_t>(i)];
        }
        coeff = next;
    }
    return coeff;
}

// 直接积分 nodal basis，生成求积权重。
// 这是构造 Gauss-Radau 规则时的最后一步。
Eigen::VectorXd lagrange_weights_on_reference(const Eigen::VectorXd& x) {
    const int m = static_cast<int>(x.size());
    Eigen::VectorXd w = Eigen::VectorXd::Zero(m);

    for (int i = 0; i < m; ++i) {
        std::vector<double> other;
        other.reserve(static_cast<std::size_t>(m - 1));
        double denom = 1.0;
        for (int j = 0; j < m; ++j) {
            if (j == i) {
                continue;
            }
            other.push_back(x(j));
            denom *= x(i) - x(j);
        }

        std::vector<double> basis = polynomial_from_roots(other);
        for (double& c : basis) {
            c /= denom;
        }

        const int deg = static_cast<int>(basis.size()) - 1;
        double integral = 0.0;
        for (int k = 0; k <= deg; ++k) {
            const int power = deg - k;
            const double coeff = basis[static_cast<std::size_t>(k)];
            const double upper = 1.0;
            const double lower = (power % 2 == 0) ? -1.0 : 1.0;
            integral += coeff * (upper - lower) / (power + 1.0);
        }
        w(i) = integral;
    }

    return w;
}

}  // namespace

std::pair<Eigen::VectorXd, Eigen::VectorXd> gauss_radau_right_rule(int m) {
    if (m < 1) {
        throw std::invalid_argument("m must be a positive integer.");
    }
    if (m == 1) {
        Eigen::VectorXd s(1);
        Eigen::VectorXd omega(1);
        s << 1.0;
        omega << 1.0;
        return {s, omega};
    }

    // Radau 节点来自 P_m(x) - P_{m-1}(x) 的根，其中 x = 1 被固定在右端点。
    std::vector<double> Pm = legendre_coeff_desc(m);
    std::vector<double> Pm1 = legendre_coeff_desc(m - 1);
    std::vector<double> Pm1_pad = pad_left(Pm1, static_cast<int>(Pm.size()));
    std::vector<double> poly(Pm.size(), 0.0);
    for (int i = 0; i < static_cast<int>(Pm.size()); ++i) {
        poly[static_cast<std::size_t>(i)] =
            Pm[static_cast<std::size_t>(i)] - Pm1_pad[static_cast<std::size_t>(i)];
    }

    std::vector<double> x_all = roots_real_companion(poly);
    std::vector<double> x_int;
    for (double x : x_all) {
        if (x < 1.0 - 1.0e-9) {
            x_int.push_back(x);
        }
    }
    if (static_cast<int>(x_int.size()) != m - 1) {
        if (static_cast<int>(x_all.size()) < m) {
            throw std::runtime_error("Failed to compute enough Gauss-Radau nodes.");
        }
        x_int.assign(x_all.begin(), x_all.begin() + (m - 1));
    }

    Eigen::VectorXd x(m);
    for (int i = 0; i < m - 1; ++i) {
        x(i) = std::max(-1.0, std::min(1.0, x_int[static_cast<std::size_t>(i)]));
    }
    x(m - 1) = 1.0;

    // 先在 [-1,1] 上求权重，再线性映射到 [0,1]。
    Eigen::VectorXd w_ref = lagrange_weights_on_reference(x);
    Eigen::VectorXd s = 0.5 * (x.array() + 1.0).matrix();
    Eigen::VectorXd omega = 0.5 * w_ref;

    std::vector<int> perm(m);
    for (int i = 0; i < m; ++i) {
        perm[static_cast<std::size_t>(i)] = i;
    }
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return s(a) < s(b); });
    Eigen::VectorXd s_sorted(m);
    Eigen::VectorXd omega_sorted(m);
    for (int i = 0; i < m; ++i) {
        s_sorted(i) = s(perm[static_cast<std::size_t>(i)]);
        omega_sorted(i) = omega(perm[static_cast<std::size_t>(i)]);
    }
    s_sorted(m - 1) = 1.0;
    return {s_sorted, omega_sorted};
}

// NewtonCollocationRule 是旧接口名，但当前实现使用的是右端 Gauss-Radau 规则。
// 这样既保留了 MATLAB 里时间推进代码的调用习惯，也避免了再维护一套旧式求积公式。
std::pair<Eigen::VectorXd, Eigen::VectorXd> newton_collocation_rule(int n_integral) {
    return gauss_radau_right_rule(n_integral);
}

}  // namespace qtensor
