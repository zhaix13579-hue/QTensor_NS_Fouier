#pragma once

#include "types.hpp"
#include <vector>

namespace qtensor {

ProjectionResult projection2_qepsilon(const Eigen::Vector3d& lambda,
                                      double epsilon = 1.0e-6,
                                      bool verbose = false);

Eigen::VectorXd apply_mobility_blocks_legendre(const Eigen::MatrixXd& blocks,
                                               const Eigen::VectorXd& x);

Eigen::MatrixXd mobility_block_eigenvalues(const Eigen::MatrixXd& blocks);

MobilityResult assemble_mobility_legendre(
    const Eigen::VectorXd& q,
    const LegendreDirichletDisc& disc,
    const std::vector<Eigen::Vector3d>* a_i,
    int iter_time,
    double epsilon_projection,
    bool use_parallel_m4tensor = false,
    int parallel_workers = 0,
    bool keep_m_eigenvalues = false);

}  // namespace qtensor
