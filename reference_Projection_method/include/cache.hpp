#pragma once

#include "types.hpp"
#include <Eigen/Dense>
#include <string>

namespace qtensor {

// 模拟期间不变量的预计算缓存。
// 构造时一次性计算 Newton-Collocation 求积规则和 Dirichlet 边界值，
// 避免在 GMRES 热路径和时间推进循环中重复计算。
struct SimulationCache {
    // 缓存的 Newton-Collocation 求积节点和权重（仅依赖 N_integral）
    Eigen::VectorXd collocation_nodes;
    Eigen::VectorXd collocation_weights;

    // 缓存的 Dirichlet 边界 Q 值（时间无关的 anchoring 类型下不变）
    // 长度为 ndof，仅 boundary_dofs 位置有非零值
    Eigen::VectorXd q_bc;

    // 缓存的离散结构引用
    LegendreDirichletDisc disc;

    // 一次性预计算所有缓存值
    static SimulationCache create(const SolverParams& params);

    // 刷新边界值（如需支持时变边界条件）
    void update_dirichlet_bc(double t, AnchoringType anchoring);
};

}  // namespace qtensor
