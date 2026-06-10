#pragma once

#include "types.hpp"
#include <string>

namespace qtensor {

const char* initial_condition_type_name(InitialConditionType initial_condition);
InitialConditionType initial_condition_type_from_string(const std::string& text);

Eigen::VectorXd initial_condition_values(const LegendreDirichletDisc& disc,
                                         const SolverParams& params,
                                         double t0 = 0.0);

}  // namespace qtensor
