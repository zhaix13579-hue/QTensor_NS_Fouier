#include "kernel_reference_io.hpp"
#include "model_kernels.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace be;

namespace {
Block5Field block5_from_flat_step(const std::vector<double>& flat, int step, int n) {
    const int N = n*n;
    const int count = 25*N;
    const int offset = step*count;
    if((int)flat.size() < offset + count) throw std::runtime_error("invalid stepped block5 flat length");
    Block5Field B;
    B.n = n;
    B.N = N;
    B.block.resize(N);
    for(int k=0; k<N; ++k) for(int i=0; i<25; ++i) B.block[k][i] = flat[offset + 25*k + i];
    return B;
}

Vec slice_vec(const std::vector<double>& v, int offset, int count) {
    if((int)v.size() < offset + count) throw std::runtime_error("slice out of range");
    return Vec(v.begin() + offset, v.begin() + offset + count);
}

struct ErrorStats {
    double max_abs = 0.0;
    double rel_l2 = 0.0;
};

ErrorStats error_stats(const Vec& got, const Vec& want) {
    if(got.size() != want.size()) throw std::runtime_error("error_stats size mismatch");
    double max_abs = 0.0;
    double num = 0.0;
    double den = 0.0;
    for(size_t i=0; i<got.size(); ++i) {
        const double d = got[i]-want[i];
        max_abs = std::max(max_abs, std::abs(d));
        num += d*d;
        den += want[i]*want[i];
    }
    return {max_abs, std::sqrt(num)/std::max(1.0, std::sqrt(den))};
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_short_trajectory_compare_periodic tests/data/short_trajectory_periodic_n4_steps5_seed10.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const ShortTrajectoryPeriodicReference ref = read_short_trajectory_periodic_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    ModelParams P;
    P.c02 = ref.c02;
    P.c21 = ref.c21;
    P.c22 = ref.c22;
    P.c24 = ref.c24;
    P.rhos = ref.rhos;
    P.eta = ref.eta;

    SolverParams S;
    S.n = ref.n;
    S.Length = ref.Length;
    S.newton_max = ref.nmax;
    S.newton_tol = ref.newton_rel_tol;
    S.gmres_tol = ref.gmres_tol;
    S.gmres_max = std::min(5000, 8*ref.n*ref.n);
    S.verbose = false;

    PeriodicSpectral2D D(ref.n, ref.Length);
    const int N = ref.n*ref.n;
    const int state_count = ref.components*N;
    Vec q = slice_vec(ref.q_frames, 0, state_count);
    Vec p = slice_vec(ref.p_frames, 0, N);

    double worst_q_rel = 0.0;
    double worst_p_rel = 0.0;
    double worst_energy_abs = 0.0;
    double worst_energy_rel = 0.0;
    bool failed = false;

    const double energy0 = total_energy_periodic(q, ref.n, D, P).total;
    std::cout << "step 0 q_rel=0 p_rel=0 energy_matlab=" << ref.energy_frames[0]
              << " energy_cpp=" << energy0
              << " energy_abs=" << std::abs(energy0-ref.energy_frames[0]) << "\n";

    for(int step=0; step<ref.steps; ++step) {
        const Block5Field M = block5_from_flat_step(ref.M_blocks, step, ref.n);
        const Block5Field M_inv = block5_from_flat_step(ref.M_inv_blocks, step, ref.n);
        const Block5Field m4P = block5_from_flat_step(ref.m4P_blocks, step, ref.n);
        const Block5Field Q4 = block5_from_flat_step(ref.Q4_blocks, step, ref.n);

        const PeriodicFullStepResult got = step_periodic_full_newton(q, p, M, M_inv, m4P, Q4, ref.n, D, ref.dt, P, S);
        q = got.qnew;
        p = got.pnew;

        const Vec q_ref = slice_vec(ref.q_frames, (step+1)*state_count, state_count);
        const Vec p_ref = slice_vec(ref.p_frames, (step+1)*N, N);
        const auto q_err = error_stats(q, q_ref);
        const auto p_err = error_stats(p, p_ref);
        const double energy_cpp = total_energy_periodic(q, ref.n, D, P).total;
        const double energy_ref = ref.energy_frames[step+1];
        const double energy_abs = std::abs(energy_cpp - energy_ref);
        const double energy_rel = energy_abs / std::max(1.0, std::abs(energy_ref));

        worst_q_rel = std::max(worst_q_rel, q_err.rel_l2);
        worst_p_rel = std::max(worst_p_rel, p_err.rel_l2);
        worst_energy_abs = std::max(worst_energy_abs, energy_abs);
        worst_energy_rel = std::max(worst_energy_rel, energy_rel);

        std::cout << "step " << step+1 << "/" << ref.steps
                  << " matlab_newton=" << ref.newton_iters[step]
                  << " matlab_gmres=" << ref.gmres_iters[step]
                  << " cpp_newton=" << got.newton_iter
                  << " cpp_gmres=" << got.gmres_iter
                  << " cpp_relres=" << got.final_relative_residual
                  << " q_max_abs=" << q_err.max_abs
                  << " q_rel_l2=" << q_err.rel_l2
                  << " p_max_abs=" << p_err.max_abs
                  << " p_rel_l2=" << p_err.rel_l2
                  << " energy_abs=" << energy_abs
                  << " energy_rel=" << energy_rel << "\n";

        if(q_err.rel_l2 >= 1e-6 || p_err.rel_l2 >= 1e-6 || energy_rel >= 1e-8) failed = true;
    }

    std::cout << "worst q rel_l2=" << worst_q_rel << "\n";
    std::cout << "worst p rel_l2=" << worst_p_rel << "\n";
    std::cout << "worst energy abs=" << worst_energy_abs << "\n";
    std::cout << "worst energy rel=" << worst_energy_rel << "\n";

    if(failed) {
        std::cerr << "periodic short trajectory comparison failed\n";
        return 1;
    }
    std::cout << "periodic short trajectory comparison passed\n";
    return 0;
}
