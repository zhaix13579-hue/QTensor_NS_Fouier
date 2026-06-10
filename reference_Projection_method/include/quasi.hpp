#pragma once

#include "types.hpp"

namespace qtensor {

QuasiEntropy4Result quasi_entropy4(const Eigen::Vector3d& a, double s, double b);

Eigen::VectorXd quasi_entropy2(const Eigen::VectorXd& q);
bool quasi_entropy2_flag(const Eigen::VectorXd& q);
Eigen::VectorXd quasi_entropy2_dec1(const Eigen::VectorXd& q);
Eigen::MatrixXd quasi_entropy2_dec2_blocks(const Eigen::VectorXd& q);
Eigen::VectorXd quasi_entropy2_dec2_apply(const Eigen::MatrixXd& blocks,
                                          const Eigen::VectorXd& w);
Eigen::VectorXd quasi_entropy2_dec2_apply(const Eigen::VectorXd& q,
                                          const Eigen::VectorXd& w);

}  // namespace qtensor
