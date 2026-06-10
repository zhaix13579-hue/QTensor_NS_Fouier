#pragma once

#include <Eigen/Dense>
#include <utility>

namespace qtensor {

std::pair<Eigen::VectorXd, Eigen::VectorXd> gauss_radau_right_rule(int m);
std::pair<Eigen::VectorXd, Eigen::VectorXd> newton_collocation_rule(int n_integral);

}  // namespace qtensor
