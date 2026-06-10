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

void print_top_errors(const std::string& label, const Vec& got, const Vec& want, int n) {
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
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_residual_compare_periodic tests/data/residual_periodic_n8_seed6.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const ResidualPeriodicReference ref = read_residual_periodic_reference(argv[1]);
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
    const Block5Field m4P = block5_from_flat(ref.m4P_blocks, ref.n);
    const Block5Field Q4 = block5_from_flat(ref.Q4_blocks, ref.n);

    bool failed = false;
    for(const auto& c : ref.cases) {
        std::cout << "case " << c.name << "\n";
        const Vec b_left = compute_b_left_periodic(c.q_new, ref.q_old, M, m4P, Q4, ref.n, D, ref.dt, P);
        const Vec b_right = compute_b_right_periodic(ref.q_old, ref.p, M, m4P, ref.n, D, ref.dt, P);
        const Vec residual = compute_full_residual_periodic(c.q_new, ref.q_old, ref.p, M, m4P, Q4, ref.n, D, ref.dt, P);

        print_stats("b_left", b_left, c.b_left);
        print_stats("b_right", b_right, c.b_right);
        const auto e = error_stats(residual, c.residual);
        std::cout << "residual max_abs=" << e.max_abs << "\n";
        std::cout << "residual rel_l2=" << e.rel_l2 << "\n";
        print_top_errors("residual", residual, c.residual, ref.n);
        if(e.max_abs >= 1e-8 || e.rel_l2 >= 1e-8) failed = true;
    }

    if(failed) {
        std::cerr << "periodic residual comparison failed\n";
        return 1;
    }
    std::cout << "periodic residual comparison passed\n";
    return 0;
}
