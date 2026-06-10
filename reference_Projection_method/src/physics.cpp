#include "physics.hpp"
#include "legendre.hpp"
#include "quasi.hpp"
#include "legendre_utils.hpp"

#include <stdexcept>

namespace qtensor {
namespace {

// 二阶导数计算（内部使用，返回 detail::LegendreSecondDerivatives）
detail::LegendreSecondDerivatives legendre_second_derivatives_q(const Eigen::VectorXd& q,
                                                                const LegendreDirichletDisc& disc) {
    if (q.size() != disc.ndof) {
        throw std::invalid_argument("q has the wrong length.");
    }

    detail::LegendreSecondDerivatives d;
    const int n = disc.n;
    for (int a = 0; a < 5; ++a) {
        auto F = detail::component_matrix_view(q, a, n);

        Eigen::MatrixXd Fxx = F * disc.Dxx.transpose();
        Eigen::MatrixXd Fxy = disc.Dy * F * disc.Dx.transpose();
        Eigen::MatrixXd Fyy = disc.Dyy * F;

        d.qxx[a] = detail::matrix_to_vector(Fxx);
        d.qxy[a] = detail::matrix_to_vector(Fxy);
        d.qyy[a] = detail::matrix_to_vector(Fyy);
    }
    return d;
}

}  // namespace

Eigen::VectorXd mu_minus_legendre_c24_zero(const Eigen::VectorXd& q, double c02) {
    Eigen::VectorXd mu_minus = Eigen::VectorXd::Zero(q.size());
    const double lambda[5] = {2.0 / 3.0, 2.0, 0.5, 0.5, 0.5};
    for (int a = 0; a < 5; ++a) {
        detail::component_view(mu_minus, a) = lambda[a] * c02 * detail::component_view(q, a);
    }
    return mu_minus;
}

Eigen::VectorXd nu_plus_legendre_c24_zero(const Eigen::VectorXd& q,
                                          const LegendreDirichletDisc& disc,
                                          double c21,
                                          double c22) {
    const int n = disc.n;
    const int v_l = 5 * n * n;
    Eigen::VectorXd nu_plus = Eigen::VectorXd::Zero(v_l);

    detail::LegendreSecondDerivatives d = legendre_second_derivatives_q(q, disc);
    Eigen::VectorXd xi_dec1 = quasi_entropy2_dec1(q);
    const double lambda[5] = {2.0 / 3.0, 2.0, 0.5, 0.5, 0.5};

    const auto& qxx = d.qxx;
    const auto& qxy = d.qxy;
    const auto& qyy = d.qyy;

    // 分量 0 的组装
    {
        auto lap_0 = qxx[0] + qyy[0];
        auto xi_view = detail::component_view(xi_dec1, 0);
        Eigen::VectorXd comp = xi_view - lambda[0] * c21 * lap_0
            - c22 * (4.0 / 9.0 * qxx[0] + 1.0 / 9.0 * qyy[0]
                     - 1.0 / 3.0 * qyy[1] + 1.0 / 6.0 * qxy[2]);
        detail::set_component(nu_plus, 0, comp);
    }

    // 分量 1 的组装
    {
        auto lap_1 = qxx[1] + qyy[1];
        auto xi_view = detail::component_view(xi_dec1, 1);
        Eigen::VectorXd comp = xi_view - lambda[1] * c21 * lap_1
            - c22 * (-1.0 / 3.0 * qyy[0] + qyy[1] + 0.5 * qxy[2]);
        detail::set_component(nu_plus, 1, comp);
    }

    // 分量 2 的组装
    {
        auto lap_2 = qxx[2] + qyy[2];
        auto xi_view = detail::component_view(xi_dec1, 2);
        Eigen::VectorXd comp = xi_view - lambda[2] * c21 * lap_2
            - 0.5 * c22 * (1.0 / 3.0 * qxy[0] + qxy[1] + 0.5 * qxx[2] + 0.5 * qyy[2]);
        detail::set_component(nu_plus, 2, comp);
    }

    // 分量 3 的组装
    {
        auto lap_3 = qxx[3] + qyy[3];
        auto xi_view = detail::component_view(xi_dec1, 3);
        Eigen::VectorXd comp = xi_view - lambda[3] * c21 * lap_3
            - 0.5 * c22 * (0.5 * qxx[3] + 0.5 * qxy[4]);
        detail::set_component(nu_plus, 3, comp);
    }

    // 分量 4 的组装
    {
        auto lap_4 = qxx[4] + qyy[4];
        auto xi_view = detail::component_view(xi_dec1, 4);
        Eigen::VectorXd comp = xi_view - lambda[4] * c21 * lap_4
            - 0.5 * c22 * (0.5 * qxy[3] + 0.5 * qyy[4]);
        detail::set_component(nu_plus, 4, comp);
    }

    return nu_plus;
}

Eigen::VectorXd dnu_plus_legendre_c24_zero(const Eigen::VectorXd& q,
                                           const Eigen::VectorXd& w,
                                           const LegendreDirichletDisc& disc,
                                           double c21,
                                           double c22) {
    DnuPlusLegendreCache cache = make_dnu_plus_legendre_cache(q, disc, c21, c22);
    return dnu_plus_legendre_c24_zero(cache, w, disc);
}

DnuPlusLegendreCache make_dnu_plus_legendre_cache(const Eigen::VectorXd& q,
                                                  const LegendreDirichletDisc& disc,
                                                  double c21,
                                                  double c22) {
    const int n = disc.n;
    const int v_l = 5 * n * n;
    if (q.size() != v_l) {
        throw std::invalid_argument("q must have length 5*n*n.");
    }

    DnuPlusLegendreCache cache;
    cache.n = n;
    cache.ndof = v_l;
    cache.c21 = c21;
    cache.c22 = c22;
    cache.entropy_hessian_blocks = quasi_entropy2_dec2_blocks(q);
    return cache;
}

Eigen::VectorXd dnu_plus_legendre_c24_zero(const DnuPlusLegendreCache& cache,
                                           const Eigen::VectorXd& w,
                                           const LegendreDirichletDisc& disc) {
    const int n = disc.n;
    const int v_l = 5 * n * n;
    if (cache.n != n || cache.ndof != v_l || w.size() != v_l) {
        throw std::invalid_argument("dnu cache, disc, and w sizes are inconsistent.");
    }

    detail::LegendreSecondDerivatives dw = legendre_second_derivatives_q(w, disc);
    Eigen::VectorXd xiw = quasi_entropy2_dec2_apply(cache.entropy_hessian_blocks, w);

    // 使用 const 引用而非按值拷贝（消除 14 次 O(n²) 堆分配）
    const auto& w1_xx = dw.qxx[0];
    const auto& w3_xx = dw.qxx[2];
    const auto& w4_xx = dw.qxx[3];
    const auto& w1_xy = dw.qxy[0];
    const auto& w2_xy = dw.qxy[1];
    const auto& w3_xy = dw.qxy[2];
    const auto& w4_xy = dw.qxy[3];
    const auto& w5_xy = dw.qxy[4];
    const auto& w1_yy = dw.qyy[0];
    const auto& w2_yy = dw.qyy[1];
    const auto& w3_yy = dw.qyy[2];
    const auto& w5_yy = dw.qyy[4];

    const Eigen::VectorXd lap_w1 = dw.qxx[0] + dw.qyy[0];
    const Eigen::VectorXd lap_w2 = dw.qxx[1] + dw.qyy[1];
    const Eigen::VectorXd lap_w3 = dw.qxx[2] + dw.qyy[2];
    const Eigen::VectorXd lap_w4 = dw.qxx[3] + dw.qyy[3];
    const Eigen::VectorXd lap_w5 = dw.qxx[4] + dw.qyy[4];

    // 使用 component_view（零拷贝）替代 component（堆分配拷贝）
    auto xiw1 = detail::component_view(xiw, 0);
    auto xiw2 = detail::component_view(xiw, 1);
    auto xiw3 = detail::component_view(xiw, 2);
    auto xiw4 = detail::component_view(xiw, 3);
    auto xiw5 = detail::component_view(xiw, 4);

    Eigen::VectorXd Jw = Eigen::VectorXd::Zero(v_l);
    detail::set_component(Jw, 0,
        xiw1 - 2.0 / 3.0 * cache.c21 * lap_w1 -
        cache.c22 * (4.0 / 9.0 * w1_xx + 1.0 / 9.0 * w1_yy - 1.0 / 3.0 * w2_yy +
                     1.0 / 6.0 * w3_xy));
    detail::set_component(Jw, 1,
        xiw2 - 2.0 * cache.c21 * lap_w2 -
        cache.c22 * (-1.0 / 3.0 * w1_yy + 0.5 * w3_xy + w2_yy));
    detail::set_component(Jw, 2,
        xiw3 - 0.5 * cache.c21 * lap_w3 -
        cache.c22 * (1.0 / 6.0 * w1_xy + 0.5 * w2_xy + 0.25 * w3_xx + 0.25 * w3_yy));
    detail::set_component(Jw, 3,
                  xiw4 - 0.5 * cache.c21 * lap_w4 -
                  0.25 * cache.c22 * (w4_xx + w5_xy));
    detail::set_component(Jw, 4,
                  xiw5 - 0.5 * cache.c21 * lap_w5 -
                  0.25 * cache.c22 * (w4_xy + w5_yy));
    return Jw;
}

double total_energy_legendre(const Eigen::VectorXd& q,
                             const LegendreDirichletDisc& disc,
                             double c02,
                             double c21,
                             double c22,
                             double c24) {
    if (c24 != 0.0) {
        throw std::invalid_argument("The Legendre-Dirichlet example currently supports c24 = 0.");
    }

    LegendreDerivatives d = legendre_derivatives_q(q, disc);
    const auto& q1 = d.qv[0];
    const auto& q2 = d.qv[1];
    const auto& q3 = d.qv[2];
    const auto& q4 = d.qv[3];
    const auto& q5 = d.qv[4];
    Eigen::VectorXd Xi_2 = quasi_entropy2(q);

    auto density_array =
        Xi_2.array()
        - 0.5 * c02 * (
            2.0 / 3.0 * q1.array().square() + 2.0 * q2.array().square()
            + 0.5 * q3.array().square() + 0.5 * q4.array().square() + 0.5 * q5.array().square())
        + 0.5 * c21 * (
            2.0 / 3.0 * d.qx[0].array().square() + 2.0 * d.qx[1].array().square()
            + 0.5 * d.qx[2].array().square() + 0.5 * d.qx[3].array().square() + 0.5 * d.qx[4].array().square()
            + 2.0 / 3.0 * d.qy[0].array().square() + 2.0 * d.qy[1].array().square()
            + 0.5 * d.qy[2].array().square() + 0.5 * d.qy[3].array().square() + 0.5 * d.qy[4].array().square())
        + 0.5 * c22 * (
            4.0 / 9.0 * d.qx[0].array() * d.qx[0].array()
            + 0.25 * d.qx[2].array() * d.qx[2].array()
            + 0.25 * d.qx[3].array() * d.qx[3].array()
            + 2.0 / 3.0 * d.qx[0].array() * d.qy[2].array()
            - 1.0 / 3.0 * d.qx[2].array() * d.qy[0].array()
            + d.qx[2].array() * d.qy[1].array()
            + 0.5 * d.qx[3].array() * d.qy[4].array()
            + 0.25 * d.qy[2].array() * d.qy[2].array()
            + 1.0 / 9.0 * d.qy[0].array() * d.qy[0].array()
            + d.qy[1].array() * d.qy[1].array()
            + 0.25 * d.qy[4].array() * d.qy[4].array());

    Eigen::Map<const Eigen::VectorXd> w2_flat(disc.W2.data(), disc.W2.size());
    return density_array.matrix().dot(w2_flat);
}

}  // namespace qtensor
