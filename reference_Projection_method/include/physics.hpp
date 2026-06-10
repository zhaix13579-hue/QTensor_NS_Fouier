#pragma once

#include "types.hpp"

namespace qtensor {

struct DnuPlusLegendreCache {
    int n = 0;
    int ndof = 0;
    double c21 = 0.0;
    double c22 = 0.0;
    Eigen::MatrixXd entropy_hessian_blocks;
};

Eigen::VectorXd mu_minus_legendre_c24_zero(const Eigen::VectorXd& q, double c02);
Eigen::VectorXd nu_plus_legendre_c24_zero(const Eigen::VectorXd& q,
                                          const LegendreDirichletDisc& disc,
                                          double c21,
                                          double c22);
DnuPlusLegendreCache make_dnu_plus_legendre_cache(const Eigen::VectorXd& q,
                                                  const LegendreDirichletDisc& disc,
                                                  double c21,
                                                  double c22);
Eigen::VectorXd dnu_plus_legendre_c24_zero(const DnuPlusLegendreCache& cache,
                                           const Eigen::VectorXd& w,
                                           const LegendreDirichletDisc& disc);
Eigen::VectorXd dnu_plus_legendre_c24_zero(const Eigen::VectorXd& q,
                                           const Eigen::VectorXd& w,
                                           const LegendreDirichletDisc& disc,
                                           double c21,
                                           double c22);

double total_energy_legendre(const Eigen::VectorXd& q,
                             const LegendreDirichletDisc& disc,
                             double c02,
                             double c21,
                             double c22,
                             double c24);

}  // namespace qtensor
