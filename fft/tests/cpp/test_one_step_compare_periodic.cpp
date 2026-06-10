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
Block5Field block5_from_flat(const std::vector<double>& flat, int n) {
    const int N = n*n;
    if((int)flat.size() != 25*N) throw std::runtime_error("invalid block5 flat length");
    Block5Field B;
    B.n = n;
    B.N = N;
    B.block.resize(N);
    for(int k=0; k<N; ++k) for(int i=0; i<25; ++i) B.block[k][i] = flat[25*k+i];
    return B;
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

void print_stats(const std::string& name, const Vec& got, const Vec& want) {
    const auto e = error_stats(got, want);
    std::cout << name << " max_abs=" << e.max_abs << " rel_l2=" << e.rel_l2 << "\n";
}

void print_top_errors_state(const std::string& label, const Vec& got, const Vec& want, int n) {
    struct Item { double abs_err; int idx; };
    std::vector<Item> items;
    items.reserve(got.size());
    for(size_t i=0; i<got.size(); ++i) items.push_back({std::abs(got[i]-want[i]), static_cast<int>(i)});
    const int limit = std::min<int>(10, items.size());
    std::partial_sort(items.begin(), items.begin()+limit, items.end(),
        [](const Item& a, const Item& b){ return a.abs_err > b.abs_err; });
    std::cout << label << " worst 10 entries:\n";
    for(int r=0; r<limit; ++r) {
        const int idx = items[r].idx;
        const int k = idx / 8;
        const int comp = idx % 8;
        const int y = k / n;
        const int x = k % n;
        std::cout << "  comp=" << comp+1 << " x=" << x << " y=" << y
                  << " matlab=" << want[idx] << " cpp=" << got[idx]
                  << " diff=" << got[idx]-want[idx] << "\n";
    }
}

void print_top_errors_scalar_field(const std::string& label, const Vec& got, const Vec& want, int n) {
    struct Item { double abs_err; int idx; };
    std::vector<Item> items;
    items.reserve(got.size());
    for(size_t i=0; i<got.size(); ++i) items.push_back({std::abs(got[i]-want[i]), static_cast<int>(i)});
    const int limit = std::min<int>(10, items.size());
    std::partial_sort(items.begin(), items.begin()+limit, items.end(),
        [](const Item& a, const Item& b){ return a.abs_err > b.abs_err; });
    std::cout << label << " worst 10 entries:\n";
    for(int r=0; r<limit; ++r) {
        const int idx = items[r].idx;
        const int y = idx / n;
        const int x = idx % n;
        std::cout << "  x=" << x << " y=" << y
                  << " matlab=" << want[idx] << " cpp=" << got[idx]
                  << " diff=" << got[idx]-want[idx] << "\n";
    }
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_one_step_compare_periodic tests/data/one_step_periodic_n4_seed7.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const OneStepPeriodicReference ref = read_one_step_periodic_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    ModelParams P;
    P.c02 = ref.c02;
    P.c21 = ref.c21;
    P.c22 = ref.c22;
    P.c24 = ref.c24;
    P.rhos = ref.rhos;
    P.eta = ref.eta;

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Block5Field M = block5_from_flat(ref.M_blocks, ref.n);
    const Block5Field M_inv = block5_from_flat(ref.M_inv_blocks, ref.n);
    const Block5Field m4P = block5_from_flat(ref.m4P_blocks, ref.n);
    const Block5Field Q4 = block5_from_flat(ref.Q4_blocks, ref.n);

    SolverParams S;
    S.n = ref.n;
    S.Length = ref.Length;
    S.newton_max = ref.nmax;
    S.newton_tol = ref.newton_rel_tol;
    S.gmres_tol = ref.gmres_tol;
    S.gmres_max = std::min(5000, 8*ref.n*ref.n);
    S.verbose = false;

    const Vec residual_initial = compute_full_residual_periodic(ref.q_old, ref.q_old, ref.p_old, M, m4P, Q4, ref.n, D, ref.dt, P);
    print_stats("residual_initial", residual_initial, ref.residual_initial);
    std::cout << "matlab initial_residual_norm=" << ref.initial_residual_norm
              << " cpp initial_residual_norm=" << norm2(residual_initial) << "\n";

    const PeriodicFullStepResult got = step_periodic_full_newton(
        ref.q_old, ref.p_old, M, M_inv, m4P, Q4, ref.n, D, ref.dt, P, S);
    const Vec residual_tilde = compute_full_residual_periodic(got.q_tilde, ref.q_old, ref.p_old, M, m4P, Q4, ref.n, D, ref.dt, P);

    std::cout << "matlab newton_iter=" << ref.matlab_newton_iter
              << " gmres_iter_total=" << ref.matlab_gmres_iter << "\n";
    std::cout << "cpp newton_iter=" << got.newton_iter
              << " gmres_iter_total=" << got.gmres_iter
              << " converged=" << (got.converged ? 1 : 0) << "\n";
    std::cout << "matlab final_residual_norm=" << ref.final_residual_norm
              << " cpp final_residual_norm=" << got.final_residual_norm
              << " cpp final_relative_residual=" << got.final_relative_residual << "\n";

    print_stats("q_tilde", got.q_tilde, ref.q_tilde);
    print_top_errors_state("q_tilde", got.q_tilde, ref.q_tilde, ref.n);
    print_stats("residual_tilde", residual_tilde, ref.residual_tilde);
    print_top_errors_state("residual_tilde", residual_tilde, ref.residual_tilde, ref.n);
    print_stats("q_new", got.qnew, ref.q_new);
    print_top_errors_state("q_new", got.qnew, ref.q_new, ref.n);
    print_stats("p_new", got.pnew, ref.p_new);
    print_top_errors_scalar_field("p_new", got.pnew, ref.p_new, ref.n);

    const auto e_q_tilde = error_stats(got.q_tilde, ref.q_tilde);
    const auto e_res_tilde = error_stats(residual_tilde, ref.residual_tilde);
    const auto e_q_new = error_stats(got.qnew, ref.q_new);
    const auto e_p_new = error_stats(got.pnew, ref.p_new);

    if(e_q_tilde.rel_l2 >= 1e-7 || e_q_new.rel_l2 >= 1e-7 || e_p_new.rel_l2 >= 1e-7 ||
       e_res_tilde.rel_l2 >= 1e-7) {
        std::cerr << "periodic one-step Newton comparison failed\n";
        return 1;
    }
    std::cout << "periodic one-step Newton comparison passed\n";
    return 0;
}
