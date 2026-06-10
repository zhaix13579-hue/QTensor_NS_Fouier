#include "kernel_reference_io.hpp"
#include "model_kernels.hpp"
#include <algorithm>
#include <array>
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
        const int k = idx / 3;
        const int comp = idx % 3;
        const int y = k / n;
        const int x = k % n;
        std::cout << "  comp=" << comp+1 << " x=" << x << " y=" << y
                  << " matlab=" << want[idx] << " cpp=" << got[idx]
                  << " diff=" << got[idx]-want[idx] << "\n";
    }
}

Vec flatten5(const std::array<Vec,5>& fields, int n) {
    const int N = n*n;
    Vec out(5*N);
    for(int k=0; k<N; ++k) {
        for(int a=0; a<5; ++a) out[5*k+a] = fields[a][k];
    }
    return out;
}

Vec flatten_blocks(const std::array<Vec,25>& fields, int n) {
    const int N = n*n;
    Vec out(25*N);
    for(int k=0; k<N; ++k) {
        for(int a=0; a<25; ++a) out[25*k+a] = fields[a][k];
    }
    return out;
}

void q_derivatives(const Vec& q_old, int n, const PeriodicSpectral2D& D,
                   Vec& qx_out, Vec& qy_out) {
    const int N = n*n;
    std::array<Vec,5> qx, qy;
    for(int a=0; a<5; ++a) {
        Vec field(N);
        for(int k=0; k<N; ++k) field[k] = q_old[8*k+a];
        auto d = D.all(field);
        qx[a] = std::move(d.fx);
        qy[a] = std::move(d.fy);
    }
    qx_out = flatten5(qx, n);
    qy_out = flatten5(qy, n);
}

void mu_derivatives(const Vec& mu, int n, const PeriodicSpectral2D& D,
                    Vec& mux_out, Vec& muy_out) {
    const int N = n*n;
    std::array<Vec,5> mux, muy;
    for(int a=0; a<5; ++a) {
        Vec field(N);
        for(int k=0; k<N; ++k) field[k] = mu[5*k+a];
        auto d = D.all(field);
        mux[a] = std::move(d.fx);
        muy[a] = std::move(d.fy);
    }
    mux_out = flatten5(mux, n);
    muy_out = flatten5(muy, n);
}

void block_derivatives(const Block5Field& B, int n, const PeriodicSpectral2D& D,
                       Vec& Bx_out, Vec& By_out) {
    const int N = n*n;
    std::array<Vec,25> Bx, By;
    for(int beta=0; beta<5; ++beta) {
        for(int alpha=0; alpha<5; ++alpha) {
            const int ba = 5*beta + alpha;
            Vec field(N);
            for(int k=0; k<N; ++k) field[k] = M5(B.block[k], beta, alpha);
            auto d = D.all(field);
            Bx[ba] = std::move(d.fx);
            By[ba] = std::move(d.fy);
        }
    }
    Bx_out = flatten_blocks(Bx, n);
    By_out = flatten_blocks(By, n);
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_div_n_mu_s_compare tests/data/div_n_mu_s_periodic_n8_seed3.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const DivNMuSReference ref = read_div_n_mu_s_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Block5Field B = block5_from_flat(ref.B_blocks, ref.n);

    Vec qx, qy, mux, muy, Bx, By;
    q_derivatives(ref.q_old, ref.n, D, qx, qy);
    mu_derivatives(ref.mu, ref.n, D, mux, muy);
    block_derivatives(B, ref.n, D, Bx, By);

    print_stats("qx", qx, ref.qx);
    print_stats("qy", qy, ref.qy);
    print_stats("mux", mux, ref.mux);
    print_stats("muy", muy, ref.muy);
    print_stats("Bx", Bx, ref.Bx_blocks);
    print_stats("By", By, ref.By_blocks);

    const Vec got = compute_div_n_mu_s_periodic(ref.q_old, ref.mu, B, ref.n, D);
    const auto e = error_stats(got, ref.div_n_mu_s);

    std::cout << "computeDivNMuS max_abs=" << e.max_abs << "\n";
    std::cout << "computeDivNMuS rel_l2=" << e.rel_l2 << "\n";
    print_top_errors(got, ref.div_n_mu_s, ref.n);
    if(e.max_abs >= 1e-10 || e.rel_l2 >= 1e-10) {
        std::cerr << "computeDivNMuS comparison failed\n";
        return 1;
    }
    std::cout << "computeDivNMuS comparison passed\n";
    return 0;
}
