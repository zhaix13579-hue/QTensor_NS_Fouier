#pragma once

#include "types.hpp"
#include <vector>

namespace qtensor {

// 第一步：一阶隐式格式
StepResult qtensor_first_step_legendre_dirichlet(const Eigen::VectorXd& q0,
                                                 const LegendreDirichletDisc& disc,
                                                 const SolverParams& params,
                                                 const std::vector<Eigen::Vector3d>* a_i,
                                                 int step_index,
                                                 bool keep_m_eigenvalues = false);

// 后续步：二阶 BDF 格式
StepResult qtensor_step_legendre_dirichlet(const Eigen::VectorXd& qprev,
                                           const Eigen::VectorXd& qcur,
                                           const LegendreDirichletDisc& disc,
                                           const SolverParams& params,
                                           const std::vector<Eigen::Vector3d>* a_i,
                                           int step_index,
                                           bool keep_m_eigenvalues = false);

// 参考解主循环
ReferenceResult run_reference_solution(const SolverParams& input_params);

}  // namespace qtensor
