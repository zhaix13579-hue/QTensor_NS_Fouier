#pragma once

#include "types.hpp"
#include <vector>

namespace qtensor {

LegendreLobattoData legendre_lobatto(int N);
LegendreDirichletDisc legendre_dirichlet_discretization(int N);
std::vector<int> legendre_dirichlet_dofs(const std::vector<int>& nodes);
LegendreDerivatives legendre_derivatives_q(const Eigen::VectorXd& q,
                                           const LegendreDirichletDisc& disc);

}  // namespace qtensor
