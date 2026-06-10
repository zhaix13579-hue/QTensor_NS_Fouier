#pragma once

#include "be2/admissibility.hpp"
#include "be2/chemistry.hpp"
#include "be2/closure.hpp"

namespace be2 {

struct BlockField {
    int ny = 0;
    int nx = 0;
    int rows = 0;
    int cols = 0;
    std::vector<double> data;

    BlockField() = default;
    BlockField(int ny_in, int nx_in, int rows_in, int cols_in);

    int points() const { return ny * nx; }
    double& operator()(int point, int row, int col);
    double operator()(int point, int row, int col) const;
};

struct ClosureField {
    Field qbar_proj;
    QfieldProjectionInfo proj_info;
    BlockField M;
    BlockField M_inv;
    BlockField N;
    BlockField M4;
};

ClosureField closure_from_qbar_periodic(
    const Field& qbar,
    const ClosureBfgsOptions& opts = ClosureBfgsOptions(),
    double epsilon = 1.0e-5);

Field apply_block5(const BlockField& blocks, const Field& x);

Field advect_vfield_periodic(const Field& v_adv, const Field& v_target, const PeriodicOps& ops);
Field pressure_gradient_periodic(const Field& p, const PeriodicOps& ops);
Field div_sym_kappa_periodic(const Field& v, const PeriodicOps& ops);
Field gradQ_dot_mu_periodic(const Field& q, const Field& mu, const PeriodicOps& ops);
Field kappaTN_projection_periodic(const Field& v, const ClosureField& closure, const PeriodicOps& ops);
Field div_N_mu_periodic(const ClosureField& closure, const Field& mu, const PeriodicOps& ops);
Field div_kappaM4_periodic(const Field& v, const ClosureField& closure, const PeriodicOps& ops);

}  // namespace be2

