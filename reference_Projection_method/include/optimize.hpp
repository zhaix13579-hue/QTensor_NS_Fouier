#pragma once

#include "types.hpp"
#include <functional>

namespace qtensor {

BfgsResult bfgs(Eigen::Matrix3d Hessian,
                const Eigen::Vector3d& a0,
                int max_iteration,
                double TOL,
                double s,
                double b);

double line_search(const std::function<double(double)>& phi,
                   const std::function<double(double)>& dif,
                   const std::function<int(double)>& mark);

}  // namespace qtensor
