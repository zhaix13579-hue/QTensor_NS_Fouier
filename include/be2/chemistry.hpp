#pragma once

#include "be2/operators.hpp"

#include <vector>

namespace be2 {

struct ChemistryParams {
    double c02 = 20.0;
    double c21 = 0.16;
    double c22 = 0.20;
    double c24 = 0.05;
    bool debug_c24_zero = false;
};

struct RadauRule {
    std::vector<double> s;
    std::vector<double> w;
};

Field quasi_entropy2_dec1(const Field& q);
Field quasi_entropy2_dec2_apply(const Field& q, const Field& h);
Field mu_minus(const Field& q, const PeriodicOps& ops, ChemistryParams params = ChemistryParams());
Field mu_plus(const Field& q, const PeriodicOps& ops, ChemistryParams params = ChemistryParams());
Field Dmu_plus_jvp(
    const Field& q,
    const Field& h,
    const PeriodicOps& ops,
    ChemistryParams params = ChemistryParams());
RadauRule radau01_rule(int nq = 5);
Field Iplus_radau_periodic(
    const Field& q_new,
    const Field& q_old,
    const PeriodicOps& ops,
    ChemistryParams params = ChemistryParams(),
    int radau_nq = 5);
Field Iplus_radau_periodic_jvp(
    const Field& h,
    const Field& q_new,
    const Field& q_old,
    const PeriodicOps& ops,
    ChemistryParams params = ChemistryParams(),
    int radau_nq = 5);

}  // namespace be2
