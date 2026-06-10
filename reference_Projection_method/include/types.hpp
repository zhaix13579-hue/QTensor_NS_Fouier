#pragma once

#include <Eigen/Dense>
#include <array>
#include <string>
#include <vector>

namespace qtensor {

enum class AnchoringType {
    NormalAnchoring,
    ParallelAnchoring,
    TangentCcw45Anchoring,
    RadialDefectAnchoring,
    VerticalAnchoring,
    SmoothEfficiencyAnchoring,
};

enum class InitialConditionType {
    HarmonicExtension,
    WorsDiagonalDefect,
    WorsDiagonalVerticalDefect,
    RadialHedgehogDefect,
    DoubleHalfDefect,
    SmoothEfficiency,
};

// quasi_entropy4(a,s,b) 的返回值。
// xi4 是目标函数值，gradient 是对 a=(a1,a2,a3) 的梯度；
// label_pd 表示当前 a 是否让所有正定性判据通过，1 为可用，0 为不可用。
struct QuasiEntropy4Result {
    double xi4;
    Eigen::Vector3d gradient;
    int label_pd;
};

// BFGS 求解出的闭包参数 a，以及实际迭代次数。
struct BfgsResult {
    Eigen::Vector3d a;
    int iter;
    int line_search_steps;
};

// 单个网格点上的四阶闭包 mobility。
// M 和 M_inv 都是 5x5，因为每个网格点有 5 个独立 Q-tensor 分量。
// a_now 会作为下一步同一网格点 BFGS 的初值，减少迭代次数。
struct M4TensorResult {
    Eigen::Matrix<double, 5, 5> M;
    Eigen::Matrix<double, 5, 5> M_inv;
    Eigen::Vector3d a_now;
    int iter;
    int line_search_steps;
};

// 一维 Legendre-Gauss-Lobatto 离散数据。
// x/w 是节点和权重；D/D2 分别把节点值映射到一阶、二阶导数。
struct LegendreLobattoData {
    Eigen::VectorXd x;
    Eigen::VectorXd w;
    Eigen::MatrixXd D;
    Eigen::MatrixXd D2;
};

// 二维张量积 Legendre-Dirichlet 网格。
struct LegendreDirichletDisc {
    int N;
    int n;
    int ndof;
    Eigen::VectorXd x;
    Eigen::VectorXd y;
    Eigen::MatrixXd xx;
    Eigen::MatrixXd yy;
    Eigen::VectorXd wx;
    Eigen::VectorXd wy;
    Eigen::MatrixXd W2;
    Eigen::MatrixXd Dx;
    Eigen::MatrixXd Dy;
    Eigen::MatrixXd Dxx;
    Eigen::MatrixXd Dyy;
    std::vector<int> boundary_nodes;
    std::vector<int> interior_nodes;
    std::vector<int> boundary_dofs;
    std::vector<int> interior_dofs;
};

// 对 q 的所有一阶、二阶空间导数。
struct LegendreDerivatives {
    std::array<Eigen::VectorXd, 5> qv;
    std::array<Eigen::VectorXd, 5> qx;
    std::array<Eigen::VectorXd, 5> qy;
    std::array<Eigen::VectorXd, 5> qxx;
    std::array<Eigen::VectorXd, 5> qxy;
    std::array<Eigen::VectorXd, 5> qyy;
};

// 特征值投影到安全物理区域 Q_epsilon 后的结果。
struct ProjectionResult {
    Eigen::Vector3d lambda;
    bool projected;
    int region_id;
};

// 一次 mobility 装配和一次 Newton 步的诊断信息。
struct MobilityDiagnostics {
    int projection_count = 0;
    double assembly_wall_seconds = 0.0;
    double eigen_wall_seconds = 0.0;
    double projection_wall_seconds = 0.0;
    double point_loop_wall_seconds = 0.0;
    double m4tensor_wall_seconds = 0.0;
    double m4tensor_wall_mean = 0.0;
    double m4tensor_wall_max = 0.0;
    double m4tensor_wall_min = 0.0;
    double m4tensor_iter_mean = 0.0;
    int m4tensor_iter_max = 0;
    int m4tensor_iter_total = 0;
    int m4tensor_line_search_steps_total = 0;
    int m4tensor_calls = 0;
    bool parallel_m4tensor = false;
    int parallel_worker_count = 1;

    double newton_initial_residual = 0.0;
    double newton_final_residual = 0.0;
    double newton_relative_residual = 0.0;
    double newton_absolute_tol = 0.0;
    double newton_relative_tol = 0.0;
    bool newton_converged = false;
    int gmres_total_iter = 0;
    Eigen::VectorXd newton_residual_history;
    Eigen::VectorXd newton_alpha_history;
    Eigen::VectorXd gmres_relres_history;
    Eigen::VectorXi gmres_iter_history;
};

// 全网格 mobility 装配结果。
struct MobilityResult {
    Eigen::MatrixXd M;
    Eigen::MatrixXd M_inv;
    Eigen::MatrixXd M_eigenvalues;
    std::vector<Eigen::Vector3d> a_now;
    MobilityDiagnostics diag;
};

// 参考解程序的所有可调参数。
struct SolverParams {
    int N = 31;
    double time = 200.0;
    int Nt = 200000;
    double dt = 1.0e-3;
    double c02 = 20.0;
    double c21 = 1.6e-1;
    double c22 = 2.0e-1;
    double c24 = 0.0;
    int N_integral = 5;
    double epsilon_projection = 1.0e-5;
    int newton_maxit = 100;
    double newton_tol = 1.0e-7;
    double newton_abs_tol = 1.0e-13;
    double linear_tol = 1.0e-12;
    int linear_maxit = 0;
    int linear_restart = 0;
    bool enable_steady_stop = true;
    double steady_q_rel_tol = 1.0e-10;
    double steady_energy_rel_tol = 1.0e-12;
    int steady_patience = 20;
    int steady_min_steps = 1000;
    bool parallel_m4tensor = true;
    int parallel_workers = 10;
    bool parallel_operator = false;
    bool save_qn_history = true;
    bool save_m_eigenvalues = false;
    int stop_step = 0;
    AnchoringType anchoring = AnchoringType::ParallelAnchoring;
    InitialConditionType initial_condition = InitialConditionType::HarmonicExtension;
    double initial_s0 = 0.60;
    double initial_core_radius = 0.12;
    double initial_transition_width = 0.05;
    double initial_half_defect_distance = 0.35;
    double initial_phase_shift = 0.0;
    std::string output_dir = "cpp_eigen/output";
    std::string qn_history_dir = "cpp_eigen/output/qn_steps";
    std::string m_eigenvalue_dir;
};

// 单个时间步返回值。
struct StepResult {
    Eigen::VectorXd q;
    Eigen::MatrixXd M_eigenvalues;
    int niter = 0;
    int lin_iter = 0;
    std::vector<Eigen::Vector3d> a_now;
    MobilityDiagnostics diag;
};

// 整个参考解运行期间的逐步统计量。
struct ReferenceStats {
    double wall_seconds = 0.0;
    int completed_steps = 0;
    int requested_steps = 0;
    double stop_time = 0.0;
    bool stopped_early = false;
    std::string stop_reason = "completed_requested_steps";
    int steady_counter = 0;
    Eigen::VectorXd energy;
    Eigen::VectorXd boundary_error;
    Eigen::VectorXd step_seconds;
    Eigen::VectorXi nnewton;
    Eigen::VectorXi nlinear;
    Eigen::VectorXd newton_initial_residual;
    Eigen::VectorXd newton_final_residual;
    Eigen::VectorXd newton_relative_residual;
    Eigen::VectorXi newton_converged;
    Eigen::VectorXd q_relative_change;
    Eigen::VectorXd energy_relative_change;
    Eigen::VectorXd assembly_seconds;
    Eigen::VectorXd m4tensor_seconds;
    Eigen::VectorXd newton_solve_seconds;
    Eigen::VectorXd non_mobility_seconds;
    Eigen::VectorXi m4tensor_calls;
    Eigen::VectorXi m4tensor_iter_total;
    Eigen::VectorXi m4tensor_line_search_steps_total;
    Eigen::VectorXd m4tensor_wall_max;
    Eigen::VectorXd m4tensor_iter_mean;
    Eigen::VectorXi m4tensor_iter_max;
    Eigen::VectorXi projection_count;
    Eigen::VectorXi parallel_worker_count;
    Eigen::VectorXi operator_worker_count;
};

// run_reference_solution() 的总返回值。
struct ReferenceResult {
    Eigen::VectorXd q_reference;
    Eigen::VectorXd q0;
    LegendreDirichletDisc disc;
    SolverParams params;
    ReferenceStats stats;
};

}  // namespace qtensor
