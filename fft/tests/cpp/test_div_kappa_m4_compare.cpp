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
    for(int k=0; k<N; ++k) for(int a=0; a<5; ++a) out[5*k+a] = fields[a][k];
    return out;
}

Vec flatten3(const std::array<Vec,3>& fields, int n) {
    const int N = n*n;
    Vec out(3*N);
    for(int k=0; k<N; ++k) for(int a=0; a<3; ++a) out[3*k+a] = fields[a][k];
    return out;
}

Vec flatten_blocks(const std::array<Vec,25>& fields, int n) {
    const int N = n*n;
    Vec out(25*N);
    for(int k=0; k<N; ++k) for(int a=0; a<25; ++a) out[25*k+a] = fields[a][k];
    return out;
}

struct Intermediate {
    std::array<Vec,5> q, qx, qy;
    std::array<Vec,3> vx, vy, vxx, vxy, vyy;
    std::array<Vec,25> Bv, Bx, By;
};

Intermediate build_intermediate(const Vec& q_new, const Vec& q_old, const Block5Field& B,
                                int n, const PeriodicSpectral2D& D) {
    const int N = n*n;
    Intermediate z;
    for(int a=0; a<5; ++a) {
        z.q[a].resize(N);
        for(int k=0; k<N; ++k) z.q[a][k] = q_old[8*k+a];
        auto d = D.all(z.q[a]);
        z.qx[a] = std::move(d.fx);
        z.qy[a] = std::move(d.fy);
    }
    for(int comp=0; comp<3; ++comp) {
        Vec field(N);
        for(int k=0; k<N; ++k) field[k] = q_new[8*k+5+comp];
        auto d = D.all(field);
        z.vx[comp] = std::move(d.fx);
        z.vy[comp] = std::move(d.fy);
        z.vxx[comp] = std::move(d.fxx);
        z.vxy[comp] = std::move(d.fxy);
        z.vyy[comp] = std::move(d.fyy);
    }
    for(int alpha=0; alpha<5; ++alpha) {
        for(int beta=0; beta<5; ++beta) {
            const int ab = 5*alpha + beta;
            z.Bv[ab].resize(N);
            for(int k=0; k<N; ++k) z.Bv[ab][k] = M5(B.block[k], alpha, beta);
            auto d = D.all(z.Bv[ab]);
            z.Bx[ab] = std::move(d.fx);
            z.By[ab] = std::move(d.fy);
        }
    }
    return z;
}

double pick2(const Intermediate& z, int outer, int inner, int comp, int k) {
    if(outer==0 && inner==0) return z.vxx[comp][k];
    if(outer==1 && inner==1) return z.vyy[comp][k];
    return z.vxy[comp][k];
}

void helper_terms(const Intermediate& z, int n, Vec& GV, Vec& Gq, Vec& GB) {
    const int N = n*n;
    GV.assign(2*2*3*N, 0.0);
    int pos = 0;
    for(int outer=0; outer<2; ++outer) {
        for(int inner=0; inner<2; ++inner) {
            for(int comp=0; comp<3; ++comp) {
                for(int k=0; k<N; ++k) GV[pos++] = pick2(z, outer, inner, comp, k);
            }
        }
    }

    Gq.assign(5*2*2*3*N, 0.0);
    pos = 0;
    for(int a=0; a<5; ++a) {
        for(int outer=0; outer<2; ++outer) {
            for(int inner=0; inner<2; ++inner) {
                for(int comp=0; comp<3; ++comp) {
                    for(int k=0; k<N; ++k) {
                        const double q_outer = outer==0 ? z.qx[a][k] : z.qy[a][k];
                        const double v_inner = inner==0 ? z.vx[comp][k] : z.vy[comp][k];
                        Gq[pos++] = z.q[a][k]*pick2(z, outer, inner, comp, k) + q_outer*v_inner;
                    }
                }
            }
        }
    }

    GB.assign(5*5*2*2*3*N, 0.0);
    pos = 0;
    for(int alpha=0; alpha<5; ++alpha) {
        for(int beta=0; beta<5; ++beta) {
            const int ab = 5*alpha + beta;
            for(int outer=0; outer<2; ++outer) {
                for(int inner=0; inner<2; ++inner) {
                    for(int comp=0; comp<3; ++comp) {
                        for(int k=0; k<N; ++k) {
                            const double B_outer = outer==0 ? z.Bx[ab][k] : z.By[ab][k];
                            const double v_inner = inner==0 ? z.vx[comp][k] : z.vy[comp][k];
                            GB[pos++] = z.Bv[ab][k]*pick2(z, outer, inner, comp, k) + B_outer*v_inner;
                        }
                    }
                }
            }
        }
    }
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_div_kappa_m4_compare tests/data/div_kappa_m4_periodic_n8_seed4.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const DivKappaM4Reference ref = read_div_kappa_m4_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Block5Field Q4 = block5_from_flat(ref.Q4_blocks, ref.n);
    const Intermediate z = build_intermediate(ref.q_new, ref.q_old, Q4, ref.n, D);

    print_stats("qx", flatten5(z.qx, ref.n), ref.qx);
    print_stats("qy", flatten5(z.qy, ref.n), ref.qy);
    print_stats("vx", flatten3(z.vx, ref.n), ref.vx);
    print_stats("vy", flatten3(z.vy, ref.n), ref.vy);
    print_stats("vxx", flatten3(z.vxx, ref.n), ref.vxx);
    print_stats("vxy", flatten3(z.vxy, ref.n), ref.vxy);
    print_stats("vyy", flatten3(z.vyy, ref.n), ref.vyy);
    print_stats("Bx", flatten_blocks(z.Bx, ref.n), ref.Bx_blocks);
    print_stats("By", flatten_blocks(z.By, ref.n), ref.By_blocks);

    Vec GV, Gq, GB;
    helper_terms(z, ref.n, GV, Gq, GB);
    print_stats("GV", GV, ref.GV_terms);
    print_stats("Gq", Gq, ref.Gq_terms);
    print_stats("GB", GB, ref.GB_terms);

    const Vec got = compute_div_kappa_m4_periodic(ref.q_new, ref.q_old, Q4, ref.n, D);
    const auto e = error_stats(got, ref.div_kappa_m4);

    std::cout << "computeDivKappaM4 max_abs=" << e.max_abs << "\n";
    std::cout << "computeDivKappaM4 rel_l2=" << e.rel_l2 << "\n";
    print_top_errors(got, ref.div_kappa_m4, ref.n);
    if(e.max_abs >= 1e-10 || e.rel_l2 >= 1e-10) {
        std::cerr << "computeDivKappaM4 comparison failed\n";
        return 1;
    }
    std::cout << "computeDivKappaM4 comparison passed\n";
    return 0;
}
