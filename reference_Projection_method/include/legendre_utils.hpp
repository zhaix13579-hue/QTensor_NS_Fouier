#pragma once

#include <Eigen/Dense>
#include <array>
#include <chrono>
#include <stdexcept>

namespace qtensor {
namespace detail {

// ====== Q-tensor 分量存取工具 ======

using StridedConstVectorMap = Eigen::Map<const Eigen::VectorXd, 0, Eigen::InnerStride<5>>;
using StridedVectorMap = Eigen::Map<Eigen::VectorXd, 0, Eigen::InnerStride<5>>;
using StridedConstMatrixMap =
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>,
               0,
               Eigen::Stride<Eigen::Dynamic, Eigen::Dynamic>>;

inline StridedConstVectorMap component_view(const Eigen::VectorXd& q, int a) {
    if (q.size() % 5 != 0) {
        throw std::invalid_argument("Input q must have length divisible by 5.");
    }
    return StridedConstVectorMap(q.data() + a, q.size() / 5);
}

inline StridedVectorMap component_view(Eigen::VectorXd& q, int a) {
    if (q.size() % 5 != 0) {
        throw std::invalid_argument("Input q must have length divisible by 5.");
    }
    return StridedVectorMap(q.data() + a, q.size() / 5);
}

inline StridedConstMatrixMap component_matrix_view(const Eigen::VectorXd& q, int a, int n) {
    if (a < 0 || a >= 5) {
        throw std::invalid_argument("Q component index must lie in [0, 4].");
    }
    if (n <= 0 || q.size() != 5 * n * n) {
        throw std::invalid_argument("Input q must have length 5*n*n.");
    }
    return StridedConstMatrixMap(
        q.data() + a, n, n, Eigen::Stride<Eigen::Dynamic, Eigen::Dynamic>(5 * n, 5));
}

inline Eigen::VectorXd component(const Eigen::VectorXd& q, int a) {
    const int ngrid = static_cast<int>(q.size()) / 5;
    Eigen::VectorXd out(ngrid);
    for (int k = 0; k < ngrid; ++k) {
        out(k) = q(5 * k + a);
    }
    return out;
}

inline void set_component(Eigen::VectorXd& q, int a, const Eigen::VectorXd& values) {
    for (int k = 0; k < values.size(); ++k) {
        q(5 * k + a) = values(k);
    }
}

// ====== 小工具函数 ======

inline Eigen::VectorXd square(const Eigen::VectorXd& v) {
    return v.array().square().matrix();
}

inline Eigen::VectorXd matrix_to_vector(const Eigen::MatrixXd& matrix) {
    return Eigen::Map<const Eigen::VectorXd>(matrix.data(), matrix.size());
}

inline double elapsed_seconds(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

// ====== 5x5 mobility 块乘法 ======

inline void apply_block5(const double* block, const double* x, double* y) {
    y[0] = block[0] * x[0] + block[5] * x[1] + block[10] * x[2] +
           block[15] * x[3] + block[20] * x[4];
    y[1] = block[1] * x[0] + block[6] * x[1] + block[11] * x[2] +
           block[16] * x[3] + block[21] * x[4];
    y[2] = block[2] * x[0] + block[7] * x[1] + block[12] * x[2] +
           block[17] * x[3] + block[22] * x[4];
    y[3] = block[3] * x[0] + block[8] * x[1] + block[13] * x[2] +
           block[18] * x[3] + block[23] * x[4];
    y[4] = block[4] * x[0] + block[9] * x[1] + block[14] * x[2] +
           block[19] * x[3] + block[24] * x[4];
}

// ====== 二阶导数（仅内部使用） ======

struct LegendreSecondDerivatives {
    std::array<Eigen::VectorXd, 5> qxx;
    std::array<Eigen::VectorXd, 5> qxy;
    std::array<Eigen::VectorXd, 5> qyy;
};

// ====== Director → Q-tensor 转换 ======

inline Eigen::VectorXd q_from_director(Eigen::Vector3d director, double s) {
    director.normalize();
    Eigen::Matrix3d Q =
        s * (director * director.transpose() - Eigen::Matrix3d::Identity() / 3.0);
    Eigen::VectorXd q(5);
    q << 1.5 * Q(0, 0),
        Q(1, 1) + 0.5 * Q(0, 0),
        2.0 * Q(0, 1),
        2.0 * Q(0, 2),
        2.0 * Q(1, 2);
    return q;
}

inline double smooth_efficiency_s0(double x, double y) {
    return 0.60 + 0.005 * std::sin(x + y);
}

inline Eigen::VectorXd smooth_efficiency_q(double x, double y) {
    return q_from_director(Eigen::Vector3d(1.0, 0.0, 0.0), smooth_efficiency_s0(x, y));
}

// ====== 四阶闭包预计算基矩阵 ======

struct ClosureMatrices {
    Eigen::Matrix<double, 5, 5> X1;
    Eigen::Matrix<double, 5, 5> X2;
    Eigen::Matrix<double, 5, 5> X3;
    Eigen::Matrix<double, 5, 5> X4;
    Eigen::Matrix<double, 5, 5> X5;
    Eigen::Matrix<double, 5, 5> X6;
};

// 构造闭包所需的 5x5 基矩阵。
ClosureMatrices make_closure_matrices();

// 全局单例缓存，整个程序运行期间不变。
const ClosureMatrices& closure_matrices();

}  // namespace detail
}  // namespace qtensor
