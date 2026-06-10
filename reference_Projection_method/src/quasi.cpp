#include "quasi.hpp"
#include "legendre_utils.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace qtensor {

QuasiEntropy4Result quasi_entropy4(const Eigen::Vector3d& a, double s, double b) {
    const auto& X = detail::closure_matrices();
    const double a1 = a(0);
    const double a2 = a(1);
    const double a3 = a(2);

    QuasiEntropy4Result result;
    result.xi4 = std::numeric_limits<double>::infinity();
    result.gradient.setConstant(std::numeric_limits<double>::quiet_NaN());
    result.label_pd = 0;

    Eigen::RowVector3d W1;
    W1 << (2.0 * s + 1.0) / 3.0,
        (1.0 - s + 3.0 * b) / 3.0,
        (1.0 - s - 3.0 * b) / 3.0;
    Eigen::RowVector3d W2;
    W2 << (1.0 - s) / 3.0,
        (2.0 + s - 3.0 * b) / 6.0,
        (2.0 + s + 3.0 * b) / 6.0;
    Eigen::RowVector3d T;
    T << -b, 0.5 * (s + b), 0.5 * (b - s);

    const Eigen::Matrix<double, 5, 5> sX2_plus_bX3 = s * X.X2 + b * X.X3;
    const Eigen::Matrix<double, 5, 5> PR = a1 * X.X4 + a2 * X.X5 + a3 * X.X6;
    const Eigen::Matrix<double, 5, 5> R1 =
        -1.0 / 45.0 * X.X1 - 4.0 / 21.0 * sX2_plus_bX3 + PR;
    const Eigen::Matrix<double, 5, 5> R3 =
        -1.0 / 15.0 * X.X1 + 4.0 / 7.0 * sX2_plus_bX3 + 0.5 * PR;
    const Eigen::Matrix<double, 5, 5> R4 =
        -1.0 / 60.0 * X.X1 - 1.0 / 14.0 * sX2_plus_bX3 - 0.5 * PR;

    const double Block_R22 = R1(1, 1) - b * b;
    const double Block_R12 = R1(0, 1) - s * b;
    const double Block_1 = R1(0, 0) - s * s;
    const double Block_2 =
        (R1(0, 0) - s * s) * (R1(1, 1) - b * b) -
        (R1(0, 1) - s * b) * (R1(0, 1) - s * b);
    const double Block_3 = R3(0, 0) * R3(1, 1) - R3(0, 1) * R3(0, 1);
    const double Block_4 = W2(0) * R4(4, 4) - T(0) * T(0);
    const double Block_5 = W2(2) * R4(2, 2) - T(2) * T(2);
    const double Block_6 = R4(0, 0) * R4(1, 1) - R4(0, 1) * R4(0, 1);
    const double Block_7 = W2(1) * R4(3, 3) - T(1) * T(1);

    Eigen::Matrix<double, 20, 1> pd_blocks;
    pd_blocks << Block_1, Block_2, R1(2, 2), R1(3, 3), R1(4, 4),
        R3(0, 0), Block_3, R3(2, 2), R3(3, 3), R3(4, 4),
        W1(0), W1(1), W1(2), W2(0), Block_4, W2(2), Block_5,
        W2(1), Block_6, Block_7;

    if (!((pd_blocks.array() > 0.0).all() && pd_blocks.allFinite())) {
        return result;
    }

    result.label_pd = 1;

    const double DP_1 = 1.0 / Block_2;
    const double DP_2 = 1.0 / Block_3;
    const double DP_3 = 1.0 / Block_6;
    const double DP_4 = 1.0 / R1(2, 2) + 1.0 / R3(2, 2);
    const double DP_5 = 1.0 / R1(3, 3) + 1.0 / R3(3, 3);
    const double DP_6 = 1.0 / R1(4, 4) + 1.0 / R3(4, 4);
    const double DP_7 = W2(0) / Block_4;
    const double DP_8 = W2(1) / Block_7;
    const double DP_9 = W2(2) / Block_5;

    result.xi4 =
        -std::log(Block_2) - 2.0 * std::log(Block_3) - 2.0 * std::log(Block_6) -
        (std::log(R1(2, 2)) + std::log(R1(3, 3)) + std::log(R1(4, 4)) +
         2.0 * (std::log(R3(2, 2)) + std::log(R3(3, 3)) + std::log(R3(4, 4)))) -
        2.0 * std::log(Block_4) - 2.0 * std::log(Block_7) - 2.0 * std::log(Block_5) -
        std::log(W1(0)) - std::log(W1(1)) - std::log(W1(2)) +
        10.0 * std::log(6.0) + std::log(1024.0);

    if (!std::isfinite(result.xi4)) {
        result.label_pd = 0;
        result.xi4 = std::numeric_limits<double>::infinity();
        return result;
    }

    result.gradient(0) =
        -DP_1 * (18.0 / 35.0 * Block_R22 + 1.0 / 35.0 * Block_1) -
        2.0 * DP_2 * (1.0 / 70.0 * R3(0, 0) + 9.0 / 35.0 * R3(1, 1)) +
        2.0 * DP_3 * (1.0 / 70.0 * R4(0, 0) + 9.0 / 35.0 * R4(1, 1)) +
        16.0 / 35.0 * (DP_4 + DP_5) - 4.0 / 35.0 * DP_6 +
        4.0 / 35.0 * DP_7 - 16.0 / 35.0 * DP_8 - 16.0 / 35.0 * DP_9;

    result.gradient(1) =
        -DP_1 * (27.0 / 140.0 * Block_R22 + 19.0 / 140.0 * Block_1 +
                 3.0 / 14.0 * Block_R12) -
        2.0 * DP_2 * (19.0 / 280.0 * R3(0, 0) + 27.0 / 280.0 * R3(1, 1) +
                      3.0 / 28.0 * R3(0, 1)) +
        2.0 * DP_3 * (19.0 / 280.0 * R4(0, 0) + 27.0 / 280.0 * R4(1, 1) +
                      3.0 / 28.0 * R4(0, 1)) +
        16.0 / 35.0 * (DP_4 + DP_6) - 4.0 / 35.0 * DP_5 -
        16.0 / 35.0 * DP_7 + 4.0 / 35.0 * DP_8 - 16.0 / 35.0 * DP_9;

    result.gradient(2) =
        DP_1 * (9.0 / 35.0 * Block_R22 + 1.0 / 70.0 * Block_1 +
                3.0 / 14.0 * Block_R12) +
        2.0 * DP_2 * (1.0 / 140.0 * R3(0, 0) + 9.0 / 70.0 * R3(1, 1) +
                      3.0 / 28.0 * R3(0, 1)) -
        2.0 * DP_3 * (1.0 / 140.0 * R4(0, 0) + 9.0 / 70.0 * R4(1, 1) +
                      3.0 / 28.0 * R4(0, 1)) +
        2.0 / 35.0 * (DP_5 + DP_6) - 18.0 / 35.0 * DP_4 -
        2.0 / 35.0 * DP_7 - 2.0 / 35.0 * DP_8 + 18.0 / 35.0 * DP_9;

    if (!result.gradient.allFinite()) {
        result.label_pd = 0;
        result.xi4 = std::numeric_limits<double>::infinity();
        result.gradient.setConstant(std::numeric_limits<double>::quiet_NaN());
    }

    return result;
}

Eigen::VectorXd quasi_entropy2(const Eigen::VectorXd& q) {
    auto q1_view = detail::component_view(q, 0);
    auto q2_view = detail::component_view(q, 1);
    auto q3_view = detail::component_view(q, 2);
    auto q4_view = detail::component_view(q, 3);
    auto q5_view = detail::component_view(q, 4);
    auto q1 = q1_view.array();
    auto q2 = q2_view.array();
    auto q3 = q3_view.array();
    auto q4 = q4_view.array();
    auto q5 = q5_view.array();

    Eigen::ArrayXd Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
    Eigen::ArrayXd Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
    Eigen::ArrayXd Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;

    Eigen::ArrayXd det_Q_1 =
        Q1_11 * Q1_22 * Q1_33 + 0.25 * q3 * q4 * q5 -
        0.25 * q4.square() * Q1_22 -
        0.25 * q3.square() * Q1_33 -
        0.25 * q5.square() * Q1_11;
    Eigen::ArrayXd det_Q_2 =
        Q2_11 * Q2_22 * Q2_33 - 1.0 / 32.0 * q3 * q4 * q5 -
        1.0 / 16.0 * q4.square() * Q2_22 -
        1.0 / 16.0 * q3.square() * Q2_33 -
        1.0 / 16.0 * q5.square() * Q2_11;

    return (-det_Q_1.log() - 2.0 * det_Q_2.log()).matrix();
}

bool quasi_entropy2_flag(const Eigen::VectorXd& q) {
    if (!q.allFinite()) {
        return false;
    }

    auto q1_view = detail::component_view(q, 0);
    auto q2_view = detail::component_view(q, 1);
    auto q3_view = detail::component_view(q, 2);
    auto q4_view = detail::component_view(q, 3);
    auto q5_view = detail::component_view(q, 4);
    auto q1 = q1_view.array();
    auto q2 = q2_view.array();
    auto q3 = q3_view.array();
    auto q4 = q4_view.array();
    auto q5 = q5_view.array();

    Eigen::ArrayXd Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_12 = 0.5 * q3;
    Eigen::ArrayXd Q1_13 = 0.5 * q4;
    Eigen::ArrayXd Q1_23 = 0.5 * q5;

    Eigen::ArrayXd Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
    Eigen::ArrayXd Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
    Eigen::ArrayXd Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;
    Eigen::ArrayXd Q2_12 = -0.25 * q3;
    Eigen::ArrayXd Q2_13 = -0.25 * q4;
    Eigen::ArrayXd Q2_23 = -0.25 * q5;

    Eigen::ArrayXd minor1_Q1 = Q1_11;
    Eigen::ArrayXd minor2_Q1 = Q1_11 * Q1_22 - Q1_12.square();
    Eigen::ArrayXd det_Q1 =
        Q1_11 * Q1_22 * Q1_33 + 2.0 * Q1_12 * Q1_13 * Q1_23 -
        Q1_11 * Q1_23.square() - Q1_22 * Q1_13.square() - Q1_33 * Q1_12.square();

    Eigen::ArrayXd minor1_Q2 = Q2_11;
    Eigen::ArrayXd minor2_Q2 = Q2_11 * Q2_22 - Q2_12.square();
    Eigen::ArrayXd det_Q2 =
        Q2_11 * Q2_22 * Q2_33 + 2.0 * Q2_12 * Q2_13 * Q2_23 -
        Q2_11 * Q2_23.square() - Q2_22 * Q2_13.square() - Q2_33 * Q2_12.square();

    return (minor1_Q1 > 0.0).all() && (minor2_Q1 > 0.0).all() && (det_Q1 > 0.0).all() &&
           (minor1_Q2 > 0.0).all() && (minor2_Q2 > 0.0).all() && (det_Q2 > 0.0).all();
}

Eigen::VectorXd quasi_entropy2_dec1(const Eigen::VectorXd& q) {
    const int nq = static_cast<int>(q.size());
    if (nq % 5 != 0) {
        throw std::invalid_argument("Input q must have length divisible by 5.");
    }

    auto q1_view = detail::component_view(q, 0);
    auto q2_view = detail::component_view(q, 1);
    auto q3_view = detail::component_view(q, 2);
    auto q4_view = detail::component_view(q, 3);
    auto q5_view = detail::component_view(q, 4);
    auto q1 = q1_view.array();
    auto q2 = q2_view.array();
    auto q3 = q3_view.array();
    auto q4 = q4_view.array();
    auto q5 = q5_view.array();

    Eigen::ArrayXd Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
    Eigen::ArrayXd Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
    Eigen::ArrayXd Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;

    Eigen::ArrayXd det_Q_1 =
        Q1_11 * Q1_22 * Q1_33 + 0.25 * q3 * q4 * q5 -
        0.25 * q4.square() * Q1_22 - 0.25 * q3.square() * Q1_33 -
        0.25 * q5.square() * Q1_11;
    Eigen::ArrayXd det_Q_2 =
        Q2_11 * Q2_22 * Q2_33 - 1.0 / 32.0 * q3 * q4 * q5 -
        1.0 / 16.0 * q4.square() * Q2_22 - 1.0 / 16.0 * q3.square() * Q2_33 -
        1.0 / 16.0 * q5.square() * Q2_11;

    Eigen::ArrayXd det_Q_1_inv = 1.0 / det_Q_1;
    Eigen::ArrayXd det_Q_2_inv = 1.0 / det_Q_2;
    Eigen::VectorXd xi_dec1 = Eigen::VectorXd::Zero(nq);

    Eigen::ArrayXd xi_l_1 =
        (2.0 / 3.0 * Q1_22 * Q1_33 - 1.0 / 3.0 * Q1_11 * Q1_33 -
         1.0 / 3.0 * Q1_11 * Q1_22 + 1.0 / 12.0 * q4.square() +
         1.0 / 12.0 * q3.square() - 1.0 / 6.0 * q5.square()) *
        det_Q_1_inv;
    Eigen::ArrayXd xi_r_1 =
        (-1.0 / 3.0 * Q2_22 * Q2_33 + 1.0 / 6.0 * Q2_11 * Q2_22 +
         1.0 / 6.0 * Q2_11 * Q2_33 + 1.0 / 48.0 * q5.square() -
         1.0 / 96.0 * q4.square() - 1.0 / 96.0 * q3.square()) *
        det_Q_2_inv;

    Eigen::ArrayXd xi_l_2 =
        (Q1_11 * Q1_33 - Q1_11 * Q1_22 - 0.25 * q4.square() + 0.25 * q3.square()) *
        det_Q_1_inv;
    Eigen::ArrayXd xi_r_2 =
        (-0.5 * Q2_11 * Q2_33 + 0.5 * Q2_11 * Q2_22 +
         1.0 / 32.0 * q4.square() - 1.0 / 32.0 * q3.square()) *
        det_Q_2_inv;

    Eigen::ArrayXd xi_l_3 = (0.25 * q4 * q5 - 0.5 * q3 * Q1_33) * det_Q_1_inv;
    Eigen::ArrayXd xi_r_3 = (-1.0 / 32.0 * q4 * q5 - 0.125 * q3 * Q2_33) * det_Q_2_inv;

    Eigen::ArrayXd xi_l_4 = (0.25 * q3 * q5 - 0.5 * q4 * Q1_22) * det_Q_1_inv;
    Eigen::ArrayXd xi_r_4 = (-1.0 / 32.0 * q3 * q5 - 0.125 * q4 * Q2_22) * det_Q_2_inv;

    Eigen::ArrayXd xi_l_5 = (0.25 * q3 * q4 - 0.5 * q5 * Q1_11) * det_Q_1_inv;
    Eigen::ArrayXd xi_r_5 = (-1.0 / 32.0 * q3 * q4 - 0.125 * q5 * Q2_11) * det_Q_2_inv;

    detail::component_view(xi_dec1, 0) = (-xi_l_1 - 2.0 * xi_r_1).matrix();
    detail::component_view(xi_dec1, 1) = (-xi_l_2 - 2.0 * xi_r_2).matrix();
    detail::component_view(xi_dec1, 2) = (-xi_l_3 - 2.0 * xi_r_3).matrix();
    detail::component_view(xi_dec1, 3) = (-xi_l_4 - 2.0 * xi_r_4).matrix();
    detail::component_view(xi_dec1, 4) = (-xi_l_5 - 2.0 * xi_r_5).matrix();
    return xi_dec1;
}

Eigen::MatrixXd quasi_entropy2_dec2_blocks(const Eigen::VectorXd& q) {
    const int nq = static_cast<int>(q.size());
    if (nq % 5 != 0) {
        throw std::invalid_argument("q must have length divisible by 5.");
    }

    auto q1_view = detail::component_view(q, 0);
    auto q2_view = detail::component_view(q, 1);
    auto q3_view = detail::component_view(q, 2);
    auto q4_view = detail::component_view(q, 3);
    auto q5_view = detail::component_view(q, 4);
    auto q1 = q1_view.array();
    auto q2 = q2_view.array();
    auto q3 = q3_view.array();
    auto q4 = q4_view.array();
    auto q5 = q5_view.array();

    Eigen::ArrayXd Q1_11 = 2.0 / 3.0 * q1 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_22 = -1.0 / 3.0 * q1 + q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q1_33 = -1.0 / 3.0 * q1 - q2 + 1.0 / 3.0;
    Eigen::ArrayXd Q2_11 = 1.0 / 3.0 - 1.0 / 3.0 * q1;
    Eigen::ArrayXd Q2_22 = 1.0 / 3.0 + 1.0 / 6.0 * q1 - 0.5 * q2;
    Eigen::ArrayXd Q2_33 = 1.0 / 3.0 + 1.0 / 6.0 * q1 + 0.5 * q2;

    Eigen::ArrayXd det_Q_1 =
        Q1_11 * Q1_22 * Q1_33 + 0.25 * q3 * q4 * q5 -
        0.25 * q4.square() * Q1_22 - 0.25 * q3.square() * Q1_33 -
        0.25 * q5.square() * Q1_11;
    Eigen::ArrayXd det_Q_2 =
        Q2_11 * Q2_22 * Q2_33 - 1.0 / 32.0 * q3 * q4 * q5 -
        1.0 / 16.0 * q4.square() * Q2_22 - 1.0 / 16.0 * q3.square() * Q2_33 -
        1.0 / 16.0 * q5.square() * Q2_11;

    Eigen::ArrayXd det_Q_1_inv = 1.0 / det_Q_1;
    Eigen::ArrayXd det_Q_2_inv = 1.0 / det_Q_2;

    Eigen::ArrayXd xi_l_1 =
        (2.0 / 3.0 * Q1_22 * Q1_33 - 1.0 / 3.0 * Q1_11 * Q1_33 -
         1.0 / 3.0 * Q1_11 * Q1_22 + 1.0 / 12.0 * q4.square() +
         1.0 / 12.0 * q3.square() - 1.0 / 6.0 * q5.square()) /
        det_Q_1;
    Eigen::ArrayXd xi_l_2 =
        (Q1_11 * Q1_33 - Q1_11 * Q1_22 - 0.25 * q4.square() + 0.25 * q3.square()) /
        det_Q_1;
    Eigen::ArrayXd xi_l_3 = (0.25 * q4 * q5 - 0.5 * q3 * Q1_33) / det_Q_1;
    Eigen::ArrayXd xi_l_4 = (0.25 * q3 * q5 - 0.5 * q4 * Q1_22) / det_Q_1;
    Eigen::ArrayXd xi_l_5 = (0.25 * q3 * q4 - 0.5 * q5 * Q1_11) / det_Q_1;

    Eigen::ArrayXd xi_r_1 =
        (-1.0 / 3.0 * Q2_22 * Q2_33 + 1.0 / 6.0 * Q2_11 * Q2_22 +
         1.0 / 6.0 * Q2_11 * Q2_33 + 1.0 / 48.0 * q5.square() -
         1.0 / 96.0 * q4.square() - 1.0 / 96.0 * q3.square()) /
        det_Q_2;
    Eigen::ArrayXd xi_r_2 =
        (-0.5 * Q2_11 * Q2_33 + 0.5 * Q2_11 * Q2_22 +
         1.0 / 32.0 * q4.square() - 1.0 / 32.0 * q3.square()) /
        det_Q_2;
    Eigen::ArrayXd xi_r_3 = (-1.0 / 32.0 * q4 * q5 - 0.125 * q3 * Q2_33) / det_Q_2;
    Eigen::ArrayXd xi_r_4 = (-1.0 / 32.0 * q3 * q5 - 0.125 * q4 * Q2_22) / det_Q_2;
    Eigen::ArrayXd xi_r_5 = (-1.0 / 32.0 * q3 * q4 - 0.125 * q5 * Q2_11) / det_Q_2;

    Eigen::ArrayXd b11 =
        -(-xi_l_1.square() + (4.0 / 9.0 * q1 - 2.0 / 9.0) * det_Q_1_inv) -
        2.0 * (-xi_r_1.square() - 1.0 / 18.0 * (q1 + 1.0) * det_Q_2_inv);
    Eigen::ArrayXd b12 =
        -(-xi_l_1 * xi_l_2 - 4.0 / 3.0 * q2 * det_Q_1_inv) -
        2.0 * (-xi_r_1 * xi_r_2 + 1.0 / 6.0 * q2 * det_Q_2_inv);
    Eigen::ArrayXd b13 =
        -(-xi_l_1 * xi_l_3 + 1.0 / 6.0 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_1 * xi_r_3 - 1.0 / 48.0 * q3 * det_Q_2_inv);
    Eigen::ArrayXd b14 =
        -(-xi_l_1 * xi_l_4 + 1.0 / 6.0 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_1 * xi_r_4 - 1.0 / 48.0 * q4 * det_Q_2_inv);
    Eigen::ArrayXd b15 =
        -(-xi_l_1 * xi_l_5 - 1.0 / 3.0 * q5 * det_Q_1_inv) -
        2.0 * (-xi_r_1 * xi_r_5 + 1.0 / 24.0 * q5 * det_Q_2_inv);

    Eigen::ArrayXd b21 =
        -(-xi_l_2 * xi_l_1 - 4.0 / 3.0 * q2 * det_Q_1_inv) -
        2.0 * (-xi_r_2 * xi_r_1 + 1.0 / 6.0 * q2 * det_Q_2_inv);
    Eigen::ArrayXd b22 =
        -(-xi_l_2.square() - 2.0 * Q1_11 * det_Q_1_inv) -
        2.0 * (-xi_r_2.square() - 0.5 * Q2_11 * det_Q_2_inv);
    Eigen::ArrayXd b23 =
        -(-xi_l_2 * xi_l_3 + 0.5 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_2 * xi_r_3 - 1.0 / 16.0 * q3 * det_Q_2_inv);
    Eigen::ArrayXd b24 =
        -(-xi_l_2 * xi_l_4 - 0.5 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_2 * xi_r_4 + 1.0 / 16.0 * q4 * det_Q_2_inv);
    Eigen::ArrayXd b25 =
        -(-xi_l_2 * xi_l_5) - 2.0 * (-xi_r_2 * xi_r_5);

    Eigen::ArrayXd b31 =
        -(-xi_l_3 * xi_l_1 + 1.0 / 6.0 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_3 * xi_r_1 - 1.0 / 48.0 * q3 * det_Q_2_inv);
    Eigen::ArrayXd b32 =
        -(-xi_l_3 * xi_l_2 + 0.5 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_3 * xi_r_2 - 1.0 / 16.0 * q3 * det_Q_2_inv);
    Eigen::ArrayXd b33 =
        -(-xi_l_3.square() - 0.5 * Q1_33 * det_Q_1_inv) -
        2.0 * (-xi_r_3.square() - 0.125 * Q2_33 * det_Q_2_inv);
    Eigen::ArrayXd b34 =
        -(-xi_l_3 * xi_l_4 + 0.25 * q5 * det_Q_1_inv) -
        2.0 * (-xi_r_3 * xi_r_4 - 1.0 / 32.0 * q5 * det_Q_2_inv);
    Eigen::ArrayXd b35 =
        -(-xi_l_3 * xi_l_5 + 0.25 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_3 * xi_r_5 - 1.0 / 32.0 * q4 * det_Q_2_inv);

    Eigen::ArrayXd b41 =
        -(-xi_l_4 * xi_l_1 + 1.0 / 6.0 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_4 * xi_r_1 - 1.0 / 48.0 * q4 * det_Q_2_inv);
    Eigen::ArrayXd b42 =
        -(-xi_l_4 * xi_l_2 - 0.5 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_4 * xi_r_2 + 1.0 / 16.0 * q4 * det_Q_2_inv);
    Eigen::ArrayXd b43 =
        -(-xi_l_4 * xi_l_3 + 0.25 * q5 * det_Q_1_inv) -
        2.0 * (-xi_r_4 * xi_r_3 - 1.0 / 32.0 * q5 * det_Q_2_inv);
    Eigen::ArrayXd b44 =
        -(-xi_l_4.square() - 0.5 * Q1_22 * det_Q_1_inv) -
        2.0 * (-xi_r_4.square() - 0.125 * Q2_22 * det_Q_2_inv);
    Eigen::ArrayXd b45 =
        -(-xi_l_4 * xi_l_5 + 0.25 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_4 * xi_r_5 - 1.0 / 32.0 * q3 * det_Q_2_inv);

    Eigen::ArrayXd b51 =
        -(-xi_l_5 * xi_l_1 - 1.0 / 3.0 * q5 * det_Q_1_inv) -
        2.0 * (-xi_r_5 * xi_r_1 + 1.0 / 24.0 * q5 * det_Q_2_inv);
    Eigen::ArrayXd b52 =
        -(-xi_l_5 * xi_l_2) - 2.0 * (-xi_r_5 * xi_r_2);
    Eigen::ArrayXd b53 =
        -(-xi_l_5 * xi_l_3 + 0.25 * q4 * det_Q_1_inv) -
        2.0 * (-xi_r_5 * xi_r_3 - 1.0 / 32.0 * q4 * det_Q_2_inv);
    Eigen::ArrayXd b54 =
        -(-xi_l_5 * xi_l_4 + 0.25 * q3 * det_Q_1_inv) -
        2.0 * (-xi_r_5 * xi_r_4 - 1.0 / 32.0 * q3 * det_Q_2_inv);
    Eigen::ArrayXd b55 =
        -(-xi_l_5.square() - 0.5 * Q1_11 * det_Q_1_inv) -
        2.0 * (-xi_r_5.square() - 0.125 * Q2_11 * det_Q_2_inv);

    Eigen::MatrixXd blocks(25, nq / 5);
    blocks.row(0) = b11.matrix().transpose();
    blocks.row(1) = b21.matrix().transpose();
    blocks.row(2) = b31.matrix().transpose();
    blocks.row(3) = b41.matrix().transpose();
    blocks.row(4) = b51.matrix().transpose();
    blocks.row(5) = b12.matrix().transpose();
    blocks.row(6) = b22.matrix().transpose();
    blocks.row(7) = b32.matrix().transpose();
    blocks.row(8) = b42.matrix().transpose();
    blocks.row(9) = b52.matrix().transpose();
    blocks.row(10) = b13.matrix().transpose();
    blocks.row(11) = b23.matrix().transpose();
    blocks.row(12) = b33.matrix().transpose();
    blocks.row(13) = b43.matrix().transpose();
    blocks.row(14) = b53.matrix().transpose();
    blocks.row(15) = b14.matrix().transpose();
    blocks.row(16) = b24.matrix().transpose();
    blocks.row(17) = b34.matrix().transpose();
    blocks.row(18) = b44.matrix().transpose();
    blocks.row(19) = b54.matrix().transpose();
    blocks.row(20) = b15.matrix().transpose();
    blocks.row(21) = b25.matrix().transpose();
    blocks.row(22) = b35.matrix().transpose();
    blocks.row(23) = b45.matrix().transpose();
    blocks.row(24) = b55.matrix().transpose();
    return blocks;
}

Eigen::VectorXd quasi_entropy2_dec2_apply(const Eigen::MatrixXd& blocks,
                                          const Eigen::VectorXd& w) {
    const int ngrid = static_cast<int>(blocks.cols());
    if (blocks.rows() != 25 || w.size() != 5 * ngrid) {
        throw std::invalid_argument("blocks must be 25-by-Ngrid and w must have length 5*Ngrid.");
    }

    Eigen::VectorXd xiw(w.size());
    for (int k = 0; k < ngrid; ++k) {
        detail::apply_block5(blocks.data() + 25 * k, w.data() + 5 * k, xiw.data() + 5 * k);
    }
    return xiw;
}

Eigen::VectorXd quasi_entropy2_dec2_apply(const Eigen::VectorXd& q,
                                          const Eigen::VectorXd& w) {
    if (w.size() != q.size()) {
        throw std::invalid_argument("q and w must have the same length.");
    }
    return quasi_entropy2_dec2_apply(quasi_entropy2_dec2_blocks(q), w);
}

}  // namespace qtensor
