#pragma once

#include "types.hpp"
#include <optional>

namespace qtensor {

M4TensorResult m4tensor_q(const Eigen::Vector3d& eigenvalues,
                          const Eigen::Matrix3d& eigenvector,
                          const std::optional<Eigen::Vector3d>& a_i,
                          int iter_time);

}  // namespace qtensor
