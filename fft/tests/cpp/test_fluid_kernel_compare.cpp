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
    for(int k=0; k<N; ++k) {
        for(int i=0; i<25; ++i) B.block[k][i] = flat[25*k+i];
    }
    return B;
}

struct ErrorStats {
    double max_abs = 0.0;
    double rel_l2 = 0.0;
};

ErrorStats error_stats(const Vec& got, const Vec& want) {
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

void print_top_errors(const Vec& got, const Vec& want, int n) {
    struct Item { double abs_err; int idx; };
    std::vector<Item> items;
    items.reserve(got.size());
    for(size_t i=0; i<got.size(); ++i) items.push_back({std::abs(got[i]-want[i]), static_cast<int>(i)});
    const int limit = std::min<int>(10, items.size());
    std::partial_sort(items.begin(), items.begin()+limit, items.end(),
        [](const Item& a, const Item& b){ return a.abs_err > b.abs_err; });
    std::cout << "worst 10 entries:\n";
    for(int r=0; r<limit; ++r) {
        const int idx = items[r].idx;
        const int k = idx / 5;
        const int comp = idx % 5;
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
        std::cerr << "usage: test_fluid_kernel_compare tests/data/fluid_kernel_periodic_n4_seed2.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const FluidKernelReference ref = read_fluid_kernel_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Block5Field m4P = block5_from_flat(ref.m4P_blocks, ref.n);
    const Vec got = compute_kappa_t_n_projection_periodic(ref.qv_new, ref.qv_old, m4P, ref.n, D);
    const auto e = error_stats(got, ref.kappa_t_n_projection);

    std::cout << "computeKappaTNProjection max_abs=" << e.max_abs << "\n";
    std::cout << "computeKappaTNProjection rel_l2=" << e.rel_l2 << "\n";
    print_top_errors(got, ref.kappa_t_n_projection, ref.n);
    if(e.max_abs >= 1e-10 || e.rel_l2 >= 1e-10) {
        std::cerr << "computeKappaTNProjection comparison failed\n";
        return 1;
    }
    std::cout << "computeKappaTNProjection comparison passed\n";
    return 0;
}
