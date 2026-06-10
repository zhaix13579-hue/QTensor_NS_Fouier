#pragma once
#include <string>
#include <vector>

struct KernelReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> qv_old;
    std::vector<double> qv_new;
    std::vector<double> M_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> nu_plus;
    std::vector<double> nu_minus;
};

struct FluidKernelReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> qv_old;
    std::vector<double> qv_new;
    std::vector<double> M_blocks;
    std::vector<double> M_inv_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> kappa;
    std::vector<double> kappa_t_n_projection;
};

struct DivNMuSReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q_old;
    std::vector<double> mu;
    std::vector<double> B_blocks;
    std::vector<double> qx;
    std::vector<double> qy;
    std::vector<double> mux;
    std::vector<double> muy;
    std::vector<double> Bx_blocks;
    std::vector<double> By_blocks;
    std::vector<double> div_n_mu_s;
};

struct DivKappaM4Reference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q_old;
    std::vector<double> q_new;
    std::vector<double> Q4_blocks;
    std::vector<double> qx;
    std::vector<double> qy;
    std::vector<double> vx;
    std::vector<double> vy;
    std::vector<double> vxx;
    std::vector<double> vxy;
    std::vector<double> vyy;
    std::vector<double> Bx_blocks;
    std::vector<double> By_blocks;
    std::vector<double> GV_terms;
    std::vector<double> Gq_terms;
    std::vector<double> GB_terms;
    std::vector<double> div_kappa_m4;
};

struct BVecPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q_old;
    std::vector<double> q_new;
    std::vector<double> p;
    std::vector<double> M_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> nu_plus;
    std::vector<double> nu_minus;
    std::vector<double> kappa_t_n_projection;
    std::vector<double> div_n_mu_s_plus;
    std::vector<double> div_n_mu_s_minus;
    std::vector<double> div_kappa_m4;
    std::vector<double> b_left;
    std::vector<double> b_right;
};

struct ResidualPeriodicCase {
    std::string name;
    std::vector<double> q_new;
    std::vector<double> b_left;
    std::vector<double> b_right;
    std::vector<double> residual;
};

struct ResidualPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q_old;
    std::vector<double> p;
    std::vector<double> M_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<ResidualPeriodicCase> cases;
};

struct OneStepPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    int nmax = 0;
    int matlab_newton_iter = 0;
    int matlab_gmres_iter = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    double newton_rel_tol = 0.0;
    double gmres_tol = 0.0;
    double initial_residual_norm = 0.0;
    double final_residual_norm = 0.0;
    std::vector<double> q_old;
    std::vector<double> p_old;
    std::vector<double> M_blocks;
    std::vector<double> M_inv_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> q_tilde;
    std::vector<double> q_new;
    std::vector<double> p_new;
    std::vector<double> residual_initial;
    std::vector<double> residual_tilde;
};

struct EnergyPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q;
    std::vector<double> qx;
    std::vector<double> qy;
    std::vector<double> energy_components;
};

struct JacobiPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    std::vector<double> q_old;
    std::vector<double> q_new;
    std::vector<double> p;
    std::vector<double> w;
    std::vector<double> M_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> residual_base;
    std::vector<double> jacobi_g_w;
};

struct ShortTrajectoryPeriodicReference {
    std::string case_name;
    int n = 0;
    int components = 0;
    int steps = 0;
    int nmax = 0;
    double Length = 0.0;
    double dt = 0.0;
    double c02 = 0.0;
    double c21 = 0.0;
    double c22 = 0.0;
    double c24 = 0.0;
    double rhos = 0.0;
    double eta = 0.0;
    double newton_rel_tol = 0.0;
    double gmres_tol = 0.0;
    std::vector<double> q_frames;
    std::vector<double> p_frames;
    std::vector<double> energy_frames;
    std::vector<double> M_blocks;
    std::vector<double> M_inv_blocks;
    std::vector<double> m4P_blocks;
    std::vector<double> Q4_blocks;
    std::vector<double> newton_iters;
    std::vector<double> gmres_iters;
};

KernelReference read_kernel_reference(const std::string& path);
FluidKernelReference read_fluid_kernel_reference(const std::string& path);
DivNMuSReference read_div_n_mu_s_reference(const std::string& path);
DivKappaM4Reference read_div_kappa_m4_reference(const std::string& path);
BVecPeriodicReference read_bvec_periodic_reference(const std::string& path);
ResidualPeriodicReference read_residual_periodic_reference(const std::string& path);
OneStepPeriodicReference read_one_step_periodic_reference(const std::string& path);
EnergyPeriodicReference read_energy_periodic_reference(const std::string& path);
JacobiPeriodicReference read_jacobi_periodic_reference(const std::string& path);
ShortTrajectoryPeriodicReference read_short_trajectory_periodic_reference(const std::string& path);
