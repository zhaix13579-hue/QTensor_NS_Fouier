#include "mobility.hpp"
#include "m4tensor.hpp"
#include "parallel.hpp"
#include "legendre_utils.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <chrono>
#include <exception>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <vector>

#ifdef QTENSOR_USE_ACCELERATE_LAPACK
extern "C" {
void dsyev_(char* jobz,
            char* uplo,
            int* n,
            double* a,
            int* lda,
            double* w,
            double* work,
            int* lwork,
            int* info);
}
#endif

namespace qtensor {

ProjectionResult projection2_qepsilon(const Eigen::Vector3d& lambda_in,
                                      double epsilon,
                                      bool verbose) {
    if (epsilon <= 0.0 || epsilon >= 1.0 / 3.0) {
        throw std::invalid_argument("epsilon must lie in (0, 1/3).");
    }

    Eigen::Vector3d l = lambda_in;
    const Eigen::Vector3d before = l;
    l.array() -= l.mean();

    const double bar1 = l(0);
    const double bar2 = l(1);
    const double L = -1.0 / 3.0 + epsilon;
    const double U = 2.0 / 3.0 - 2.0 * epsilon;
    const double Smax = 1.0 / 3.0 - epsilon;
    const double C_low = -1.0 + 3.0 * epsilon;
    const double C_high = 1.0 - 3.0 * epsilon;
    const double tol = 100.0 * std::numeric_limits<double>::epsilon() *
                       std::max(1.0, l.lpNorm<Eigen::Infinity>());

    double lambda1 = 0.0;
    double lambda2 = 0.0;
    int region_id = 0;

    if ((bar1 >= L - tol) && (bar2 >= L - tol) && (bar1 + bar2 <= Smax + tol)) {
        lambda1 = bar1;
        lambda2 = bar2;
        region_id = 1;
    } else if ((C_low - tol <= 2.0 * bar1 + bar2) &&
               (2.0 * bar1 + bar2 <= C_high + tol) && (bar2 <= L + tol)) {
        lambda1 = bar1 + 0.5 * bar2 + 1.0 / 6.0 - 0.5 * epsilon;
        lambda2 = L;
        region_id = 2;
    } else if ((C_low - tol <= bar1 + 2.0 * bar2) &&
               (bar1 + 2.0 * bar2 <= C_high + tol) && (bar1 <= L + tol)) {
        lambda1 = L;
        lambda2 = 0.5 * bar1 + bar2 + 1.0 / 6.0 - 0.5 * epsilon;
        region_id = 3;
    } else if ((bar1 + bar2 >= Smax - tol) && (C_low - tol <= bar1 - bar2) &&
               (bar1 - bar2 <= C_high + tol)) {
        lambda1 = 0.5 * (bar1 - bar2) + 1.0 / 6.0 - 0.5 * epsilon;
        lambda2 = -0.5 * (bar1 - bar2) + 1.0 / 6.0 - 0.5 * epsilon;
        region_id = 4;
    } else if ((bar1 + 2.0 * bar2 >= C_high - tol) && (bar1 - bar2 <= C_low + tol)) {
        lambda1 = L;
        lambda2 = U;
        region_id = 5;
    } else if ((bar1 + 2.0 * bar2 <= C_low + tol) &&
               (2.0 * bar1 + bar2 <= C_low + tol)) {
        lambda1 = L;
        lambda2 = L;
        region_id = 6;
    } else if ((2.0 * bar1 + bar2 >= C_high - tol) &&
               (bar1 - bar2 >= C_high - tol)) {
        lambda1 = U;
        lambda2 = L;
        region_id = 7;
    } else {
        throw std::runtime_error("Projection2Qepsilon: uncovered case.");
    }

    Eigen::Vector3d lambda;
    lambda << lambda1, lambda2, -lambda1 - lambda2;
    ProjectionResult result;
    result.lambda = lambda;
    result.projected = (lambda - l).lpNorm<Eigen::Infinity>() > 1.0e-12;
    result.region_id = region_id;

    if (result.projected && verbose) {
        std::cout << "Projection2Qepsilon: projected, region = " << region_id
                  << ", before = (" << before(0) << ", " << before(1) << ", "
                  << before(2) << "), after = (" << lambda(0) << ", " << lambda(1)
                  << ", " << lambda(2) << "), epsilon = " << epsilon << "\n";
    }
    return result;
}

namespace {

// 把 5 个独立 Q 分量拼成一个 3x3 对称无迹张量。
// 网格点上的特征分解就是对这个矩阵做。
Eigen::Matrix3d q_tensor_at(const Eigen::VectorXd& q, int node) {
    const double q1 = q(5 * node + 0);
    const double q2 = q(5 * node + 1);
    const double q3 = q(5 * node + 2);
    const double q4 = q(5 * node + 3);
    const double q5 = q(5 * node + 4);

    Eigen::Matrix3d Q;
    Q << 2.0 / 3.0 * q1, 0.5 * q3, 0.5 * q4,
        0.5 * q3, q2 - 1.0 / 3.0 * q1, 0.5 * q5,
        0.5 * q4, 0.5 * q5, -q2 - 1.0 / 3.0 * q1;
    return 0.5 * (Q + Q.transpose());
}

bool lapack_symmetric_eigen(const Eigen::Matrix3d& Q,
                            Eigen::Vector3d& values_ascending,
                            Eigen::Matrix3d& vectors_ascending) {
#ifdef QTENSOR_USE_ACCELERATE_LAPACK
    vectors_ascending = Q;
    char jobz = 'V';
    char uplo = 'U';
    int n = 3;
    int lda = 3;
    int info = 0;
    int lwork = -1;
    double work_query = 0.0;
    dsyev_(&jobz, &uplo, &n, vectors_ascending.data(), &lda, values_ascending.data(),
           &work_query, &lwork, &info);
    if (info != 0 || work_query <= 0.0) {
        return false;
    }
    lwork = std::max(1, static_cast<int>(std::ceil(work_query)));
    std::vector<double> work_arr(static_cast<std::size_t>(lwork));
    dsyev_(&jobz, &uplo, &n, vectors_ascending.data(), &lda, values_ascending.data(),
           work_arr.data(), &lwork, &info);
    return info == 0;
#else
    (void)Q;
    (void)values_ascending;
    (void)vectors_ascending;
    return false;
#endif
}

// 对单个 3x3 对称矩阵做特征分解，并尽量复刻 MATLAB 的 Eigenvector.m。
// 关键点：
//   1) 先做 eig/QR；
//   2) 按特征值从大到小排序；
//   3) QR 后把符号对齐到 eig 的输出；
//   4) 强制右手系。
void sorted_self_adjoint_eigen(const Eigen::Matrix3d& Q,
                               Eigen::Matrix3d& eigenvalues,
                               Eigen::Matrix3d& eigenvectors) {
    Eigen::Vector3d raw_values;
    Eigen::Matrix3d raw_vectors;
    if (!lapack_symmetric_eigen(Q, raw_values, raw_vectors)) {
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(Q);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("3-by-3 Q eigen-decomposition failed.");
        }
        raw_values = solver.eigenvalues();
        raw_vectors = solver.eigenvectors();
    }

    std::array<int, 3> idx = {0, 1, 2};
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        return raw_values(a) > raw_values(b);
    });

    Eigen::Vector3d values;
    Eigen::Matrix3d vectors;
    for (int col = 0; col < 3; ++col) {
        values(col) = raw_values(idx[col]);
        vectors.col(col) = raw_vectors.col(idx[col]);
    }

    // Near repeated eigenvalues make the eigenbasis non-unique.  MATLAB/NAG and
    // Eigen/Accelerate can differ by a few ulps in how they split the repeated
    // pair, and the downstream BFGS closure can amplify that into 1e-7 mobility
    // differences.  Collapse numerically repeated pairs to their common value
    // before entering M4tensor_Q; this preserves the trace and removes an
    // arbitrary platform-dependent ordering artifact.
    const double repeat_tol =
        1.0e-14 * std::max(1.0, values.cwiseAbs().maxCoeff());
    if ((values(0) - values(1)) <= repeat_tol &&
        (values(1) - values(2)) <= repeat_tol) {
        values.setConstant(values.mean());
    } else if ((values(0) - values(1)) <= repeat_tol) {
        const double avg = 0.5 * (values(0) + values(1));
        values(0) = avg;
        values(1) = avg;
        values(2) = -values(0) - values(1);
    } else if ((values(1) - values(2)) <= repeat_tol) {
        const double avg = 0.5 * (values(1) + values(2));
        values(1) = avg;
        values(2) = avg;
        values(0) = -values(1) - values(2);
    }

    // MATLAB 里对排序后的 V 再做一次 `qr(V_sorted,0)`。
    Eigen::HouseholderQR<Eigen::Matrix3d> qr(vectors);
    Eigen::Matrix3d qmat = qr.householderQ();

    // MATLAB 随后用 dot(Q(:,m), real(V(:,idx(m)))) 修正列符号。
    for (int col = 0; col < 3; ++col) {
        if (qmat.col(col).dot(vectors.col(col)) < 0.0) {
            qmat.col(col) *= -1.0;
        }
    }

    if (qmat.determinant() < 0.0) {
        qmat.col(2) *= -1.0;
    }

    eigenvalues.setZero();
    eigenvectors = qmat;
    for (int col = 0; col < 3; ++col) {
        eigenvalues(col, col) = values(col);
    }
}

// 决定到底开多少线程。
// use_parallel_m4tensor 关闭时强制串行；parallel_workers<=0 时使用硬件并发数。
int choose_worker_count(bool use_parallel_m4tensor, int parallel_workers, int work_items) {
    if (!use_parallel_m4tensor || work_items <= 1) {
        return 1;
    }
    int requested = parallel_workers;
    if (requested <= 0) {
        static const int hw = static_cast<int>(std::thread::hardware_concurrency());
        requested = hw;
    }
    if (requested <= 0) {
        requested = 1;
    }
    return std::max(1, std::min(requested, work_items));
}

}  // namespace

Eigen::MatrixXd mobility_block_eigenvalues(const Eigen::MatrixXd& blocks) {
    if (blocks.rows() != 25) {
        throw std::invalid_argument("Mobility blocks must have size 25-by-Ngrid.");
    }

    const int Ngrid = static_cast<int>(blocks.cols());
    Eigen::MatrixXd eigenvalues(5, Ngrid);
    for (int k = 0; k < Ngrid; ++k) {
        Eigen::Map<const Eigen::Matrix<double, 5, 5>> block(blocks.data() + 25 * k);
        const Eigen::Matrix<double, 5, 5> symmetric_block =
            0.5 * (block + block.transpose());
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 5, 5>> solver(symmetric_block);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("5-by-5 mobility eigen-decomposition failed.");
        }
        eigenvalues.col(k) = solver.eigenvalues();
    }
    return eigenvalues;
}

MobilityResult assemble_mobility_legendre(const Eigen::VectorXd& q,
                                          const LegendreDirichletDisc& disc,
                                          const std::vector<Eigen::Vector3d>* a_i,
                                          int iter_time,
                                          double epsilon_projection,
                                          bool use_parallel_m4tensor,
                                          int parallel_workers,
                                          bool keep_m_eigenvalues) {
    // 这一层只做每个网格点独立的工作，适合并行。
    // 具体包括：Q 张量重构 -> 特征分解 -> 投影到安全区域 -> M4tensor_BFGS。
    const auto assembly_start = std::chrono::steady_clock::now();
    const int n = disc.n;
    const int Ngrid = n * n;
    if (q.size() != 5 * Ngrid) {
        throw std::invalid_argument("q has the wrong length for mobility assembly.");
    }
    if (a_i != nullptr && !a_i->empty() && static_cast<int>(a_i->size()) != Ngrid) {
        throw std::invalid_argument("a_i must be empty or have one Vector3d per grid node.");
    }

    MobilityResult result;
    result.M = Eigen::MatrixXd::Zero(25, Ngrid);
    result.M_inv = Eigen::MatrixXd::Zero(25, Ngrid);
    if (keep_m_eigenvalues) {
        result.M_eigenvalues = Eigen::MatrixXd::Zero(5, Ngrid);
    }
    result.a_now.assign(Ngrid, Eigen::Vector3d::Zero());
    // parallel_worker_count 记录本次实际使用了多少线程，而不是请求了多少线程。
    result.diag.parallel_worker_count =
        choose_worker_count(use_parallel_m4tensor, parallel_workers, Ngrid);
    result.diag.parallel_m4tensor = result.diag.parallel_worker_count > 1;

    // 先把每个网格点的 Q 张量特征分解出来。
    // 这一步只读 q，不依赖其他网格点，因此可以单独并行化。
    std::vector<Eigen::Matrix3d> mesh_eigenvalue(Ngrid);
    std::vector<Eigen::Matrix3d> mesh_eigenvector(Ngrid);
    const auto eigen_start = std::chrono::steady_clock::now();
    for (int k = 0; k < Ngrid; ++k) {
        sorted_self_adjoint_eigen(q_tensor_at(q, k), mesh_eigenvalue[k], mesh_eigenvector[k]);
    }
    result.diag.eigen_wall_seconds = detail::elapsed_seconds(eigen_start);

    const auto point_start = std::chrono::steady_clock::now();
    std::vector<double> projection_wall_vec(Ngrid, 0.0);
    std::vector<double> m4tensor_wall_vec(Ngrid, 0.0);
    std::vector<int> m4tensor_iter_vec(Ngrid, 0);
    std::vector<int> m4tensor_line_search_vec(Ngrid, 0);
    std::vector<char> did_project_vec(Ngrid, 0);

    // process_point 是单个网格点的完整装配流程，串行和并行路径共用它。
    auto process_point = [&](int k) {
        // 先把特征值投影到 Q_epsilon，保证后续 BFGS 迭代始终在可行区域附近。
        const auto projection_start = std::chrono::steady_clock::now();
        ProjectionResult projected =
            projection2_qepsilon(mesh_eigenvalue[k].diagonal(), epsilon_projection, false);
        const double projection_wall = detail::elapsed_seconds(projection_start);
        projection_wall_vec[static_cast<std::size_t>(k)] = projection_wall;
        did_project_vec[static_cast<std::size_t>(k)] = projected.projected ? 1 : 0;

        std::optional<Eigen::Vector3d> a_guess;
        if (a_i != nullptr && !a_i->empty()) {
            // 复用上一时间层的闭包参数，可显著减少 BFGS 迭代次数。
            a_guess = (*a_i)[k];
        }

        // 这里是真正的四阶闭包构造：M4tensor_Q 会在内部调用 BFGS。
        const auto m4_start = std::chrono::steady_clock::now();
        M4TensorResult m4 = m4tensor_q(projected.lambda, mesh_eigenvector[k], a_guess, iter_time);
        const double m4_wall = detail::elapsed_seconds(m4_start);

        // 25 = 5x5，按列主序把局部矩阵塞进全局列矩阵，避免构造大块对角矩阵。
        result.M.col(k) = Eigen::Map<const Eigen::Matrix<double, 25, 1>>(m4.M.data());
        result.M_inv.col(k) = Eigen::Map<const Eigen::Matrix<double, 25, 1>>(m4.M_inv.data());
        if (keep_m_eigenvalues) {
            const Eigen::Matrix<double, 5, 5> symmetric_m =
                0.5 * (m4.M + m4.M.transpose());
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 5, 5>> solver(symmetric_m);
            if (solver.info() != Eigen::Success) {
                throw std::runtime_error("5-by-5 mobility eigen-decomposition failed.");
            }
            result.M_eigenvalues.col(k) = solver.eigenvalues();
        }
        result.a_now[k] = m4.a_now;
        m4tensor_wall_vec[static_cast<std::size_t>(k)] = m4_wall;
        m4tensor_iter_vec[static_cast<std::size_t>(k)] = m4.iter;
        m4tensor_line_search_vec[static_cast<std::size_t>(k)] = m4.line_search_steps;
    };

    if (result.diag.parallel_m4tensor) {
        // 分块给多个线程，每个线程处理一段连续网格点。
        // 这样避免线程之间共享写冲突，因为每个 k 只写自己的那一列。
        std::vector<std::thread> threads;
        std::vector<std::exception_ptr> errors(
            static_cast<std::size_t>(result.diag.parallel_worker_count));
        threads.reserve(static_cast<std::size_t>(result.diag.parallel_worker_count));
        for (int worker = 0; worker < result.diag.parallel_worker_count; ++worker) {
            threads.emplace_back([&, worker]() {
                try {
                    // 按区间切块，最后可能略有不均匀，但实现简单、开销低。
                    const int begin = worker * Ngrid / result.diag.parallel_worker_count;
                    const int end = (worker + 1) * Ngrid / result.diag.parallel_worker_count;
                    for (int k = begin; k < end; ++k) {
                        process_point(k);
                    }
                } catch (...) {
                    errors[static_cast<std::size_t>(worker)] = std::current_exception();
                }
            });
        }
        for (std::thread& thread : threads) {
            thread.join();
        }
        for (const auto& error : errors) {
            if (error) {
                std::rethrow_exception(error);
            }
        }
    } else {
        // 串行路径保留与 MATLAB 更一致的执行顺序，便于调试和对比。
        for (int k = 0; k < Ngrid; ++k) {
            process_point(k);
        }
    }
    // point_loop_wall_seconds 只覆盖网格点循环本身，不含外层输入校验等开销。
    result.diag.point_loop_wall_seconds = detail::elapsed_seconds(point_start);

    // 汇总所有网格点的统计量。
    result.diag.assembly_wall_seconds = detail::elapsed_seconds(assembly_start);
    result.diag.projection_wall_seconds =
        std::accumulate(projection_wall_vec.begin(), projection_wall_vec.end(), 0.0);
    result.diag.projection_count =
        std::accumulate(did_project_vec.begin(), did_project_vec.end(), 0);
    result.diag.m4tensor_wall_seconds = result.diag.point_loop_wall_seconds;
    result.diag.m4tensor_calls = Ngrid;
    result.diag.m4tensor_iter_total =
        std::accumulate(m4tensor_iter_vec.begin(), m4tensor_iter_vec.end(), 0);
    result.diag.m4tensor_line_search_steps_total =
        std::accumulate(m4tensor_line_search_vec.begin(), m4tensor_line_search_vec.end(), 0);

    if (Ngrid > 0) {
        const auto minmax_wall =
            std::minmax_element(m4tensor_wall_vec.begin(), m4tensor_wall_vec.end());
        result.diag.m4tensor_wall_mean =
            std::accumulate(m4tensor_wall_vec.begin(), m4tensor_wall_vec.end(), 0.0) /
            static_cast<double>(Ngrid);
        result.diag.m4tensor_wall_min = *minmax_wall.first;
        result.diag.m4tensor_wall_max = *minmax_wall.second;
        result.diag.m4tensor_iter_mean =
            static_cast<double>(result.diag.m4tensor_iter_total) / static_cast<double>(Ngrid);
        result.diag.m4tensor_iter_max =
            *std::max_element(m4tensor_iter_vec.begin(), m4tensor_iter_vec.end());
    }

    return result;
}

Eigen::VectorXd apply_mobility_blocks_legendre(const Eigen::MatrixXd& blocks,
                                               const Eigen::VectorXd& x) {
    const int Ngrid = static_cast<int>(blocks.cols());
    if (blocks.rows() != 25) {
        throw std::invalid_argument("Mobility blocks must have size 25-by-Ngrid.");
    }
    if (x.size() != 5 * Ngrid) {
        throw std::invalid_argument("Vector length must be 5*Ngrid.");
    }

    Eigen::VectorXd y(x.size());
#ifdef QTENSOR_USE_OPENMP
#pragma omp parallel for schedule(static) if (operator_runtime_workers() > 1 && Ngrid >= 256)
#endif
    for (int k = 0; k < Ngrid; ++k) {
        detail::apply_block5(blocks.data() + 25 * k, x.data() + 5 * k, y.data() + 5 * k);
    }
    return y;
}

}  // namespace qtensor
