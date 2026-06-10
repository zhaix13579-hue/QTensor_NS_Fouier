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

void print_vector_stats(const std::string& name, const Vec& got, const Vec& want) {
    const auto e = error_stats(got, want);
    std::cout << name << " max_abs=" << e.max_abs << " rel_l2=" << e.rel_l2 << "\n";
}

Vec interleaved_derivative(const Vec& qv, int n, const PeriodicSpectral2D& D, bool x_direction) {
    const int N = n*n;
    if((int)qv.size() != 8*N) throw std::runtime_error("state length mismatch");
    Vec out(8*N, 0.0);
    for(int a=0; a<8; ++a) {
        Vec f(N);
        for(int k=0; k<N; ++k) f[k] = qv[8*k+a];
        const auto r = D.all(f);
        const Vec& d = x_direction ? r.fx : r.fy;
        for(int k=0; k<N; ++k) out[8*k+a] = d[k];
    }
    return out;
}

Vec components_to_vec(const PeriodicEnergyComponents& E) {
    return Vec{E.kinetic, E.entropy, E.bulk, E.elastic_c21, E.elastic_c22, E.elastic_c24, E.total};
}

void print_component_table(const Vec& got, const Vec& want) {
    static const char* names[7] = {
        "kinetic", "entropy", "bulk", "elastic_c21", "elastic_c22", "elastic_c24", "total"
    };
    std::cout << "energy component errors:\n";
    for(int i=0; i<7; ++i) {
        const double diff = got[i] - want[i];
        const double rel = std::abs(diff) / std::max(1.0, std::abs(want[i]));
        std::cout << "  " << names[i]
                  << " matlab=" << want[i]
                  << " cpp=" << got[i]
                  << " abs=" << std::abs(diff)
                  << " rel=" << rel << "\n";
    }
}
}

int main(int argc, char** argv) {
    if(argc != 2) {
        std::cerr << "usage: test_energy_compare_periodic tests/data/energy_periodic_n8_seed8.txt\n";
        return 2;
    }
    {
        std::ifstream check(argv[1]);
        if(!check) {
            std::cerr << "reference file not found: " << argv[1] << "\n";
            return 77;
        }
    }

    const EnergyPeriodicReference ref = read_energy_periodic_reference(argv[1]);
    if(ref.components != 8) throw std::runtime_error("expected 8-component state");

    ModelParams P;
    P.c02 = ref.c02;
    P.c21 = ref.c21;
    P.c22 = ref.c22;
    P.c24 = ref.c24;
    P.rhos = ref.rhos;
    P.eta = ref.eta;

    PeriodicSpectral2D D(ref.n, ref.Length);
    const Vec qx = interleaved_derivative(ref.q, ref.n, D, true);
    const Vec qy = interleaved_derivative(ref.q, ref.n, D, false);
    print_vector_stats("qx", qx, ref.qx);
    print_vector_stats("qy", qy, ref.qy);

    const PeriodicEnergyComponents E_from_dumped_derivatives =
        total_energy_periodic_from_derivatives(ref.q, ref.qx, ref.qy, ref.n, ref.Length, P);
    const PeriodicEnergyComponents E_from_cpp_derivatives =
        total_energy_periodic(ref.q, ref.n, D, P);

    const Vec got_dumped = components_to_vec(E_from_dumped_derivatives);
    const Vec got_cpp_deriv = components_to_vec(E_from_cpp_derivatives);
    print_component_table(got_dumped, ref.energy_components);
    print_vector_stats("energy_components_from_dumped_derivatives", got_dumped, ref.energy_components);
    print_vector_stats("energy_components_from_cpp_derivatives", got_cpp_deriv, ref.energy_components);

    const auto e_qx = error_stats(qx, ref.qx);
    const auto e_qy = error_stats(qy, ref.qy);
    const auto e_energy = error_stats(got_cpp_deriv, ref.energy_components);
    if(e_qx.max_abs >= 1e-10 || e_qx.rel_l2 >= 1e-10 ||
       e_qy.max_abs >= 1e-10 || e_qy.rel_l2 >= 1e-10 ||
       e_energy.max_abs >= 1e-10 || e_energy.rel_l2 >= 1e-10) {
        std::cerr << "periodic energy comparison failed\n";
        return 1;
    }
    std::cout << "periodic energy comparison passed\n";
    return 0;
}
