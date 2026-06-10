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
struct ErrorStats {
    double max_abs = 0.0;
    double rel_l2 = 0.0;
};

ErrorStats error_stats(const Vec& got, const Vec& want) {
    double max_abs = 0.0;
    double num = 0.0;
    double den = 0.0;
    for(size_t i=0; i<got.size(); ++i) {
        const double d = got[i] - want[i];
        max_abs = std::max(max_abs, std::abs(d));
        num += d*d;
        den += want[i]*want[i];
    }
    return {max_abs, std::sqrt(num) / std::max(1.0, std::sqrt(den))};
}

void print_top_errors(const std::string& name, const Vec& got, const Vec& want, int n) {
    struct Item { double abs_err; int idx; };
    std::vector<Item> items;
    items.reserve(got.size());
    for(size_t i=0; i<got.size(); ++i) items.push_back({std::abs(got[i]-want[i]), static_cast<int>(i)});
    std::partial_sort(items.begin(), items.begin()+std::min<int>(10, items.size()), items.end(),
        [](const Item& a, const Item& b){ return a.abs_err > b.abs_err; });
    std::cout << name << " largest errors\n";
    const int limit = std::min<int>(10, items.size());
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

bool check_vector(const std::string& name, const Vec& got, const Vec& want, int n) {
    const auto e = error_stats(got, want);
    std::cout << name << " max_abs=" << e.max_abs << " rel_l2=" << e.rel_l2 << "\n";
    const bool ok = e.max_abs < 1e-8 && e.rel_l2 < 1e-8;
    if(!ok) print_top_errors(name, got, want, n);
    return ok;
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_nu_compare tests/data/kernel_periodic_n4_seed1.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const KernelReference ref = read_kernel_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    ModelParams P;
    P.c02 = ref.c02;
    P.c21 = ref.c21;
    P.c22 = ref.c22;
    P.c24 = ref.c24;
    P.rhos = ref.rhos;
    P.eta = ref.eta;

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Vec q5_new = q_only5(ref.qv_new, ref.n);
    const Vec nu_p = nu_plus_basic(q5_new, ref.n, D, P);
    const Vec nu_m = nu_minus_basic(ref.qv_old, ref.n, D, P);

    bool ok = true;
    ok = check_vector("nu_plus", nu_p, ref.nu_plus, ref.n) && ok;
    ok = check_vector("nu_minus", nu_m, ref.nu_minus, ref.n) && ok;
    if(!ok) {
        std::cerr << "nu comparison failed\n";
        return 1;
    }
    std::cout << "nu comparison passed\n";
    return 0;
}
