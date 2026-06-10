#include "cache.hpp"
#include "dirichlet.hpp"
#include "legendre.hpp"
#include "quadrature.hpp"

namespace qtensor {

SimulationCache SimulationCache::create(const SolverParams& params) {
    SimulationCache cache;

    // 预计算 Newton-Collocation 求积规则（在整个模拟期间不变）
    auto [nodes, weights] = newton_collocation_rule(params.N_integral);
    cache.collocation_nodes = std::move(nodes);
    cache.collocation_weights = std::move(weights);

    // 预计算离散结构
    cache.disc = legendre_dirichlet_discretization(params.N);

    // 预计算 Dirichlet 边界值（时间无关）
    cache.q_bc = dirichlet_values(cache.disc, 0.0, params.anchoring);

    return cache;
}

void SimulationCache::update_dirichlet_bc(double t, AnchoringType anchoring) {
    q_bc = dirichlet_values(disc, t, anchoring);
}

}  // namespace qtensor
