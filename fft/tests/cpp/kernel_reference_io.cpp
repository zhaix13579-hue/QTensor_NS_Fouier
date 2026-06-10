#include "kernel_reference_io.hpp"
#include <fstream>
#include <stdexcept>

namespace {
void require_token(std::istream& in, const std::string& expected) {
    std::string got;
    if(!(in >> got)) throw std::runtime_error("missing token: " + expected);
    if(got != expected) throw std::runtime_error("expected token " + expected + ", got " + got);
}

std::vector<double> read_vector(std::istream& in, int count) {
    std::vector<double> v(count);
    for(double& x : v) {
        if(!(in >> x)) throw std::runtime_error("truncated numeric vector");
    }
    return v;
}
}

KernelReference read_kernel_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open kernel reference file: " + path);

    KernelReference ref;
    require_token(in, "BE_KERNEL_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "qv_old");
    ref.qv_old = read_vector(in, ref.components * N);
    require_token(in, "qv_new");
    ref.qv_new = read_vector(in, ref.components * N);
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "nu_plus");
    ref.nu_plus = read_vector(in, 5 * N);
    require_token(in, "nu_minus");
    ref.nu_minus = read_vector(in, 5 * N);
    return ref;
}

FluidKernelReference read_fluid_kernel_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open fluid kernel reference file: " + path);

    FluidKernelReference ref;
    require_token(in, "BE_FLUID_KERNEL_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "qv_old");
    ref.qv_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "qv_new");
    ref.qv_new = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "M_inv_blocks");
    ref.M_inv_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "kappa");
    ref.kappa = read_vector(in, 6 * N);
    require_token(in, "section");
    require_token(in, "kappa_t_n_projection");
    ref.kappa_t_n_projection = read_vector(in, 5 * N);
    return ref;
}

DivNMuSReference read_div_n_mu_s_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open DivNMuS reference file: " + path);

    DivNMuSReference ref;
    require_token(in, "BE_DIV_N_MU_S_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "mu");
    ref.mu = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "B_blocks");
    ref.B_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "qx");
    ref.qx = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "qy");
    ref.qy = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "mux");
    ref.mux = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "muy");
    ref.muy = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "Bx_blocks");
    ref.Bx_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "By_blocks");
    ref.By_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "div_n_mu_s");
    ref.div_n_mu_s = read_vector(in, 3 * N);
    return ref;
}

DivKappaM4Reference read_div_kappa_m4_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open DivKappaM4 reference file: " + path);

    DivKappaM4Reference ref;
    require_token(in, "BE_DIV_KAPPA_M4_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "q_new");
    ref.q_new = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "qx");
    ref.qx = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "qy");
    ref.qy = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "vx");
    ref.vx = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "vy");
    ref.vy = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "vxx");
    ref.vxx = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "vxy");
    ref.vxy = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "vyy");
    ref.vyy = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "Bx_blocks");
    ref.Bx_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "By_blocks");
    ref.By_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "GV_terms");
    ref.GV_terms = read_vector(in, 2 * 2 * 3 * N);
    require_token(in, "section");
    require_token(in, "Gq_terms");
    ref.Gq_terms = read_vector(in, 5 * 2 * 2 * 3 * N);
    require_token(in, "section");
    require_token(in, "GB_terms");
    ref.GB_terms = read_vector(in, 5 * 5 * 2 * 2 * 3 * N);
    require_token(in, "section");
    require_token(in, "div_kappa_m4");
    ref.div_kappa_m4 = read_vector(in, 3 * N);
    return ref;
}

BVecPeriodicReference read_bvec_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic b-vector reference file: " + path);

    BVecPeriodicReference ref;
    require_token(in, "BE_BVEC_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "q_new");
    ref.q_new = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "p");
    ref.p = read_vector(in, N);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "nu_plus");
    ref.nu_plus = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "nu_minus");
    ref.nu_minus = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "kappa_t_n_projection");
    ref.kappa_t_n_projection = read_vector(in, 5 * N);
    require_token(in, "section");
    require_token(in, "div_n_mu_s_plus");
    ref.div_n_mu_s_plus = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "div_n_mu_s_minus");
    ref.div_n_mu_s_minus = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "div_kappa_m4");
    ref.div_kappa_m4 = read_vector(in, 3 * N);
    require_token(in, "section");
    require_token(in, "b_left");
    ref.b_left = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "b_right");
    ref.b_right = read_vector(in, ref.components * N);
    return ref;
}

ResidualPeriodicReference read_residual_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic residual reference file: " + path);

    ResidualPeriodicReference ref;
    require_token(in, "BE_RESIDUAL_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;
    require_token(in, "num_cases");
    int num_cases = 0;
    in >> num_cases;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "p");
    ref.p = read_vector(in, N);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);

    ref.cases.resize(num_cases);
    for(int c=0; c<num_cases; ++c) {
        require_token(in, "case_name");
        if(!(in >> ref.cases[c].name)) throw std::runtime_error("missing residual case name");
        require_token(in, "section");
        require_token(in, "q_new");
        ref.cases[c].q_new = read_vector(in, ref.components * N);
        require_token(in, "section");
        require_token(in, "b_left");
        ref.cases[c].b_left = read_vector(in, ref.components * N);
        require_token(in, "section");
        require_token(in, "b_right");
        ref.cases[c].b_right = read_vector(in, ref.components * N);
        require_token(in, "section");
        require_token(in, "residual");
        ref.cases[c].residual = read_vector(in, ref.components * N);
    }
    return ref;
}

OneStepPeriodicReference read_one_step_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic one-step reference file: " + path);

    OneStepPeriodicReference ref;
    require_token(in, "BE_ONE_STEP_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;
    require_token(in, "solver");
    in >> ref.nmax >> ref.newton_rel_tol >> ref.gmres_tol;
    require_token(in, "matlab_iters");
    in >> ref.matlab_newton_iter >> ref.matlab_gmres_iter;
    require_token(in, "residual_norms");
    in >> ref.initial_residual_norm >> ref.final_residual_norm;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "p_old");
    ref.p_old = read_vector(in, N);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "M_inv_blocks");
    ref.M_inv_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "q_tilde");
    ref.q_tilde = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "q_new");
    ref.q_new = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "p_new");
    ref.p_new = read_vector(in, N);
    require_token(in, "section");
    require_token(in, "residual_initial");
    ref.residual_initial = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "residual_tilde");
    ref.residual_tilde = read_vector(in, ref.components * N);
    return ref;
}

EnergyPeriodicReference read_energy_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic energy reference file: " + path);

    EnergyPeriodicReference ref;
    require_token(in, "BE_ENERGY_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q");
    ref.q = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "qx");
    ref.qx = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "qy");
    ref.qy = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "energy_components");
    ref.energy_components = read_vector(in, 7);
    return ref;
}

JacobiPeriodicReference read_jacobi_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic Jacobi_G reference file: " + path);

    JacobiPeriodicReference ref;
    require_token(in, "BE_JACOBI_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_old");
    ref.q_old = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "q_new");
    ref.q_new = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "p");
    ref.p = read_vector(in, N);
    require_token(in, "section");
    require_token(in, "w");
    ref.w = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N);
    require_token(in, "section");
    require_token(in, "residual_base");
    ref.residual_base = read_vector(in, ref.components * N);
    require_token(in, "section");
    require_token(in, "jacobi_g_w");
    ref.jacobi_g_w = read_vector(in, ref.components * N);
    return ref;
}

ShortTrajectoryPeriodicReference read_short_trajectory_periodic_reference(const std::string& path) {
    std::ifstream in(path);
    if(!in) throw std::runtime_error("cannot open periodic short-trajectory reference file: " + path);

    ShortTrajectoryPeriodicReference ref;
    require_token(in, "BE_SHORT_TRAJECTORY_PERIODIC_TEST_V1");
    require_token(in, "case");
    if(!(in >> ref.case_name)) throw std::runtime_error("missing case name");
    require_token(in, "n");
    in >> ref.n;
    require_token(in, "components");
    in >> ref.components;
    require_token(in, "Length");
    in >> ref.Length;
    require_token(in, "dt");
    in >> ref.dt;
    require_token(in, "steps");
    in >> ref.steps;
    require_token(in, "params");
    in >> ref.c02 >> ref.c21 >> ref.c22 >> ref.c24 >> ref.rhos >> ref.eta;
    require_token(in, "solver");
    in >> ref.nmax >> ref.newton_rel_tol >> ref.gmres_tol;

    const int N = ref.n * ref.n;
    require_token(in, "section");
    require_token(in, "q_frames");
    ref.q_frames = read_vector(in, ref.components * N * (ref.steps + 1));
    require_token(in, "section");
    require_token(in, "p_frames");
    ref.p_frames = read_vector(in, N * (ref.steps + 1));
    require_token(in, "section");
    require_token(in, "energy_frames");
    ref.energy_frames = read_vector(in, ref.steps + 1);
    require_token(in, "section");
    require_token(in, "M_blocks");
    ref.M_blocks = read_vector(in, 25 * N * ref.steps);
    require_token(in, "section");
    require_token(in, "M_inv_blocks");
    ref.M_inv_blocks = read_vector(in, 25 * N * ref.steps);
    require_token(in, "section");
    require_token(in, "m4P_blocks");
    ref.m4P_blocks = read_vector(in, 25 * N * ref.steps);
    require_token(in, "section");
    require_token(in, "Q4_blocks");
    ref.Q4_blocks = read_vector(in, 25 * N * ref.steps);
    require_token(in, "section");
    require_token(in, "newton_iters");
    ref.newton_iters = read_vector(in, ref.steps);
    require_token(in, "section");
    require_token(in, "gmres_iters");
    ref.gmres_iters = read_vector(in, ref.steps);
    return ref;
}
