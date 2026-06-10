#pragma once

#include "types.hpp"
#include <string>

namespace qtensor {

const char* anchoring_type_name(AnchoringType anchoring);
AnchoringType anchoring_type_from_string(const std::string& text);

Eigen::VectorXd dirichlet_bc_general(double x,
                                     double y,
                                     double t,
                                     AnchoringType anchoring = AnchoringType::ParallelAnchoring);
Eigen::VectorXd dirichlet_values(const LegendreDirichletDisc& disc,
                                 double t,
                                 AnchoringType anchoring = AnchoringType::ParallelAnchoring);
Eigen::VectorXd dirichlet_extension(const LegendreDirichletDisc& disc,
                                    double t,
                                    AnchoringType anchoring = AnchoringType::ParallelAnchoring);
Eigen::VectorXd apply_dirichlet_boundary(Eigen::VectorXd q,
                                         const LegendreDirichletDisc& disc,
                                         double t,
                                         AnchoringType anchoring = AnchoringType::ParallelAnchoring);

}  // namespace qtensor
