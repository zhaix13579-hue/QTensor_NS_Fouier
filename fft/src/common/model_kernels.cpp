#include "model_kernels.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace be {
static constexpr double PI=3.141592653589793238462643383279502884;
static int id(int y,int x,int n){ return y*n+x; }

Vec q_only5(const Vec& qv, int n){ int N=n*n; Vec q5(5*N); for(int k=0;k<N;++k) for(int a=0;a<5;++a) q5[5*k+a]=qv[8*k+a]; return q5; }
void write_q_only5(Vec& qv, const Vec& q5, int n){ int N=n*n; for(int k=0;k<N;++k) for(int a=0;a<5;++a) qv[8*k+a]=q5[5*k+a]; }
Vec zero_pressure(int n){ return Vec(n*n,0.0); }

static void q_from_s_theta(double s,double theta,double& q1,double& q2,double& q3,double& q4,double& q5){
    double n1=std::cos(theta), n2=std::sin(theta), n3=0.0;
    double Q11=s*(n1*n1-1.0/3.0), Q12=s*n1*n2, Q13=s*n1*n3, Q22=s*(n2*n2-1.0/3.0), Q23=s*n2*n3;
    q1=1.5*Q11; q2=Q22+q1/3.0; q3=2*Q12; q4=2*Q13; q5=2*Q23;
}

static void q_from_s_director(double s,double n1,double n2,double n3,double& q1,double& q2,double& q3,double& q4,double& q5){
    const double Q11=s*(n1*n1-1.0/3.0);
    const double Q12=s*n1*n2;
    const double Q13=s*n1*n3;
    const double Q22=s*(n2*n2-1.0/3.0);
    const double Q23=s*n2*n3;
    q1=1.5*Q11;
    q2=Q22+q1/3.0;
    q3=2.0*Q12;
    q4=2.0*Q13;
    q5=2.0*Q23;
}

static void q_from_s_theta_beta(double s,double theta,double beta,double& q1,double& q2,double& q3,double& q4,double& q5){
    const double cb=std::cos(beta);
    const double n1=std::cos(theta)*cb;
    const double n2=std::sin(theta)*cb;
    const double n3=std::sin(beta);
    q_from_s_director(s,n1,n2,n3,q1,q2,q3,q4,q5);
}

static void q_from_matrix(const double Q[3][3], double& q1,double& q2,double& q3,double& q4,double& q5){
    q1=1.5*Q[0][0];
    q2=Q[1][1]+q1/3.0;
    q3=2.0*Q[0][1];
    q4=2.0*Q[0][2];
    q5=2.0*Q[1][2];
}

static double periodic_delta(double d, double Length){
    const double a=2.0*PI*d/Length;
    return (Length/(2.0*PI))*std::atan2(std::sin(a),std::cos(a));
}

static double deterministic_mode_phase(int comp, int kx, int ky){
    const double h=std::sin(12.9898*(comp+1)+78.233*(kx+5)+37.719*(ky+7))*43758.5453123;
    return 2.0*PI*(h-std::floor(h));
}

static double low_frequency_fourier_noise(int comp, double X, double Y, double Length){
    const double wave=2.0*PI/Length;
    double value=0.0;
    for(int kx=-3;kx<=3;++kx){
        for(int ky=-3;ky<=3;++ky){
            if(kx==0 && ky==0) continue;
            const int k2=kx*kx+ky*ky;
            if(k2>9) continue;
            const double phase=deterministic_mode_phase(comp,kx,ky);
            const double amp=0.0025/static_cast<double>(k2);
            value += amp*std::sin(wave*(kx*X+ky*Y)+phase);
        }
    }
    return value;
}

static double smooth_fourier_noise_unit(int comp, double X, double Y, double Length, int K){
    const double wave=2.0*PI/Length;
    double value=0.0;
    double norm=0.0;
    for(int kx=-K;kx<=K;++kx){
        for(int ky=-K;ky<=K;++ky){
            if(kx==0 && ky==0) continue;
            const int k2=kx*kx+ky*ky;
            if(k2>K*K) continue;
            const double amp=1.0/static_cast<double>(k2);
            const double phase=deterministic_mode_phase(comp,kx,ky);
            value += amp*std::sin(wave*(kx*X+ky*Y)+phase);
            norm += amp;
        }
    }
    return norm>0.0 ? value/norm : 0.0;
}

static double periodic_gaussian(double X,double Y,double cx,double cy,double Length,double sigma){
    const double dx=periodic_delta(X-cx,Length);
    const double dy=periodic_delta(Y-cy,Length);
    return std::exp(-(dx*dx+dy*dy)/(2.0*sigma*sigma));
}

static void rotated_biaxial_q(double phi, double beta, double& q1,double& q2,double& q3,double& q4,double& q5){
    const double c=std::cos(phi), s=std::sin(phi);
    const double cb=std::cos(beta), sb=std::sin(beta);
    const double R[3][3]={
        {c*cb, -s, c*sb},
        {s*cb,  c, s*sb},
        {-sb, 0.0, cb}
    };
    const double lam[3]={0.20,-0.05,-0.15};
    double Q[3][3]={{0.0,0.0,0.0},{0.0,0.0,0.0},{0.0,0.0,0.0}};
    for(int i=0;i<3;++i){
        for(int j=0;j<3;++j){
            for(int a=0;a<3;++a) Q[i][j]+=R[i][a]*lam[a]*R[j][a];
        }
    }
    q_from_matrix(Q,q1,q2,q3,q4,q5);
}

static void assert_periodic_admissible_initial_state(const Vec& qv, int n, const std::string& profile){
    const int N=n*n;
    for(int k=0;k<N;++k){
        const auto eig=q_eigenvalues_from_coeffs(qv[8*k],qv[8*k+1],qv[8*k+2],qv[8*k+3],qv[8*k+4]);
        for(double lam : eig){
            if(!(lam > -1.0/3.0 && lam < 2.0/3.0)){
                throw std::runtime_error("periodic initial condition '" + profile + "' violates Q eigenvalue admissibility");
            }
        }
    }
}

Vec initial_periodic(int n, double Length, const std::string& profile){
    int N=n*n; Vec qv(8*N,0.0);
    double wave=2*PI/Length, theta0=PI/6;
    for(int y=0;y<n;++y){ double Y=-Length/2.0 + Length*y/n; for(int x=0;x<n;++x){ double X=-Length/2.0 + Length*x/n; int k=id(y,x,n);
        double s=0.35, th=theta0;
        double beta=0.0;
        double v1=0.0, v2=0.0, v3=0.0;
        if(profile=="isotropic_noise"){
            for(int a=0;a<5;++a) qv[8*k+a]=low_frequency_fourier_noise(a,X,Y,Length);
            continue;
        } else if(profile=="smooth_uniaxial" || profile=="normal"){
            s=0.35;
            th=theta0+0.18*std::sin(wave*X)*std::sin(wave*Y);
        } else if(profile=="stable"){
            s=0.32;
            th=theta0+0.06*std::sin(wave*X)*std::sin(wave*Y);
        } else if(profile=="taylor_green_flow"){
            s=0.35;
            th=theta0+0.18*std::sin(wave*X)*std::sin(wave*Y);
            v1=0.08*std::sin(wave*X)*std::cos(wave*Y);
            v2=-0.08*std::cos(wave*X)*std::sin(wave*Y);
        } else if(profile=="shear_alignment_periodic"){
            s=0.35;
            th=0.20*std::sin(wave*Y);
            v1=0.06*std::sin(wave*Y);
            v2=0.004*std::sin(wave*X);
        } else if(profile=="defect_pair_periodic"){
            const double x1=-0.22*Length, x2=0.22*Length;
            const double dx1=periodic_delta(X-x1,Length);
            const double dx2=periodic_delta(X-x2,Length);
            const double dy=periodic_delta(Y,Length);
            const double a1=std::atan2(dy,dx1);
            const double a2=std::atan2(dy,dx2);
            th=theta0+0.5*a1-0.5*a2;
            const double r1=std::hypot(dx1,dy);
            const double r2=std::hypot(dx2,dy);
            const double core=0.08*Length;
            s=0.35*std::tanh(r1/core)*std::tanh(r2/core);
        } else if(profile=="biaxial_patch"){
            double b1=0.0,b2=0.0,b3=0.0,b4=0.0,b5=0.0;
            double u1=0.0,u2=0.0,u3=0.0,u4=0.0,u5=0.0;
            q_from_s_theta(0.32,theta0+0.12*std::sin(wave*X)*std::sin(wave*Y),u1,u2,u3,u4,u5);
            rotated_biaxial_q(0.35*std::sin(wave*X)+0.20*std::cos(wave*Y),0.45,b1,b2,b3,b4,b5);
            const double dx=periodic_delta(X,Length);
            const double dy=periodic_delta(Y,Length);
            const double sigma=0.18*Length;
            const double patch=std::exp(-(dx*dx+dy*dy)/(2.0*sigma*sigma));
            qv[8*k]   =(1.0-patch)*u1+patch*b1;
            qv[8*k+1] =(1.0-patch)*u2+patch*b2;
            qv[8*k+2] =(1.0-patch)*u3+patch*b3;
            qv[8*k+3] =(1.0-patch)*u4+patch*b4;
            qv[8*k+4] =(1.0-patch)*u5+patch*b5;
            continue;
        } else if(profile=="multi_defect_lattice"){
            struct Defect { double x; double y; double charge; };
            const std::array<Defect,4> defects{{
                {-0.25*Length,-0.25*Length, 0.5},
                { 0.25*Length,-0.25*Length,-0.5},
                {-0.25*Length, 0.25*Length,-0.5},
                { 0.25*Length, 0.25*Length, 0.5}
            }};
            th=theta0;
            s=0.35;
            const double core=0.06*Length;
            for(const Defect& d : defects){
                const double dx=periodic_delta(X-d.x,Length);
                const double dy=periodic_delta(Y-d.y,Length);
                th += d.charge*std::atan2(dy,dx);
                s *= std::tanh(std::hypot(dx,dy)/core);
            }
        } else if(profile=="random_director_smooth"){
            const double noise_theta=smooth_fourier_noise_unit(10,X,Y,Length,4);
            const double noise_s=smooth_fourier_noise_unit(11,X,Y,Length,3);
            th=theta0+1.25*noise_theta+0.20*std::sin(2.0*wave*X+wave*Y);
            s=std::clamp(0.34+0.06*noise_s,0.20,0.44);
        } else if(profile=="stripe_labyrinth" || profile=="labyrinth"){
            const double a=std::sin(2.0*wave*Y);
            const double b=std::sin(3.0*wave*X+0.35);
            th=0.5*std::atan2(a,b);
            s=std::clamp(0.35*(1.0-0.18*std::cos(2.0*wave*X)*std::cos(3.0*wave*Y)),0.22,0.44);
        } else if(profile=="biaxial_patch_array"){
            double u[5]{0.0,0.0,0.0,0.0,0.0};
            q_from_s_theta(0.32,theta0+0.12*std::sin(wave*X)*std::sin(wave*Y),u[0],u[1],u[2],u[3],u[4]);
            const std::array<std::array<double,2>,4> centers{{
                {-0.28*Length,-0.18*Length},
                { 0.18*Length,-0.25*Length},
                {-0.18*Length, 0.26*Length},
                { 0.26*Length, 0.20*Length}
            }};
            const double sigma=0.12*Length;
            std::array<double,4> w{};
            double total_w=0.0;
            for(size_t j=0;j<centers.size();++j){
                w[j]=periodic_gaussian(X,Y,centers[j][0],centers[j][1],Length,sigma);
                total_w += w[j];
            }
            const double norm=std::max(1.0,total_w);
            total_w=std::min(1.0,total_w);
            for(int a=0;a<5;++a) qv[8*k+a]=(1.0-total_w)*u[a];
            for(size_t j=0;j<centers.size();++j){
                double bq[5]{0.0,0.0,0.0,0.0,0.0};
                const double phi=0.35*static_cast<double>(j+1)+0.25*std::sin(wave*X+0.5*j);
                const double beta_biax=(j%2==0) ? 0.35 : -0.30;
                rotated_biaxial_q(phi,beta_biax,bq[0],bq[1],bq[2],bq[3],bq[4]);
                const double ww=w[j]/norm;
                for(int a=0;a<5;++a) qv[8*k+a] += ww*bq[a];
            }
            continue;
        } else if(profile=="nematic_droplet" || profile=="ordered_island"){
            const double dx=periodic_delta(X,Length);
            const double dy=periodic_delta(Y,Length);
            const double r=std::hypot(dx,dy);
            const double radius=0.30*Length;
            const double eps=0.045*Length;
            const double core=0.055*Length;
            s=0.38*0.5*(1.0-std::tanh((r-radius)/eps))*std::tanh(r/core);
            th=theta0+std::atan2(dy,dx);
        } else if(profile=="anti_parallel_domain_walls" || profile=="domain_walls"){
            const double h=std::tanh(std::sin(2.0*wave*Y)/0.22);
            const double theta_left=0.0;
            const double theta_right=0.5*PI;
            th=0.5*(theta_left+theta_right)+0.5*(theta_right-theta_left)*h;
            s=0.35*(1.0-0.15*(1.0-h*h));
        } else if(profile=="taylor_green_defect_pair"){
            const double x1=-0.20*Length, x2=0.22*Length;
            const double y1=-0.06*Length, y2=0.08*Length;
            const double dx1=periodic_delta(X-x1,Length);
            const double dy1=periodic_delta(Y-y1,Length);
            const double dx2=periodic_delta(X-x2,Length);
            const double dy2=periodic_delta(Y-y2,Length);
            const double a1=std::atan2(dy1,dx1);
            const double a2=std::atan2(dy2,dx2);
            const double core=0.07*Length;
            th=theta0+0.12*std::sin(wave*X+wave*Y)+0.5*a1-0.5*a2;
            s=0.35*std::tanh(std::hypot(dx1,dy1)/core)*std::tanh(std::hypot(dx2,dy2)/core);
            v1=0.075*std::sin(wave*X)*std::cos(wave*Y);
            v2=-0.075*std::cos(wave*X)*std::sin(wave*Y);
        } else if(profile=="periodic_shear_band" || profile=="shear_band"){
            const double kk=2.0;
            s=0.35;
            th=0.45*std::sin(kk*wave*Y)+0.08*std::sin(wave*X);
            v1=0.08*std::sin(kk*wave*Y);
            v2=0.006*std::sin(kk*wave*X);
        } else if(profile=="out_of_plane_helical" || profile=="helical_escape"){
            s=0.34;
            th=theta0+0.25*std::sin(wave*X)*std::sin(2.0*wave*Y);
            beta=0.42*std::sin(wave*X+0.4)*std::cos(wave*Y);
        } else if(profile=="high_low_order_quench" || profile=="order_quench"){
            const double noise_s=smooth_fourier_noise_unit(20,X,Y,Length,4);
            const double noise_theta=smooth_fourier_noise_unit(21,X,Y,Length,4);
            s=std::clamp(0.30+0.14*noise_s,0.03,0.46);
            const std::array<std::array<double,2>,3> patches{{
                {-0.30*Length, 0.10*Length},
                { 0.18*Length, 0.26*Length},
                { 0.25*Length,-0.22*Length}
            }};
            const double sigma=0.11*Length;
            for(const auto& c : patches){
                const double w=periodic_gaussian(X,Y,c[0],c[1],Length,sigma);
                s *= std::max(0.10,1.0-0.85*w);
            }
            th=theta0+1.45*noise_theta;
        } else {
            throw std::runtime_error("unknown periodic initial condition profile: " + profile);
        }
        q_from_s_theta_beta(s,th,beta,qv[8*k],qv[8*k+1],qv[8*k+2],qv[8*k+3],qv[8*k+4]);
        qv[8*k+5]=v1; qv[8*k+6]=v2; qv[8*k+7]=v3;
    }}
    assert_periodic_admissible_initial_state(qv,n,profile);
    return qv;
}

static std::array<DerivResult,5> q_derivs_from_q5(const Vec& q5,int n,const Derivative2D& D){
    int N=n*n; std::array<DerivResult,5> R; for(int a=0;a<5;++a){ Vec f(N); for(int k=0;k<N;++k) f[k]=q5[5*k+a]; R[a]=D.all(f); } return R;
}

static double gradient_hessian_contraction(const std::array<DerivResult,5>& R, int a, int k){
    static constexpr double W[5]={2.0/3.0,2.0,0.5,0.5,0.5};
    const double ax=R[a].fx[k], ay=R[a].fy[k];
    double s=0.0;
    for(int b=0;b<5;++b){
        s += W[b]*(ax*R[b].fx[k]*R[b].fxx[k]
                 + ax*R[b].fy[k]*R[b].fxy[k]
                 + ay*R[b].fx[k]*R[b].fxy[k]
                 + ay*R[b].fy[k]*R[b].fyy[k]);
    }
    return s;
}

Vec nu_plus_basic(const Vec& q5, int n, const Derivative2D& D, const ModelParams& P){
    int N=n*n; Vec nu(5*N,0.0); auto R=q_derivs_from_q5(q5,n,D); Vec xi=quasi_entropy2_grad(q5,n,false);
    for(int k=0;k<N;++k){
        double q1=q5[5*k],q2=q5[5*k+1],q3=q5[5*k+2],q4=q5[5*k+3],q5v=q5[5*k+4];
        double q1x=R[0].fx[k],q2x=R[1].fx[k],q3x=R[2].fx[k],q4x=R[3].fx[k],q5x=R[4].fx[k];
        double q1y=R[0].fy[k],q2y=R[1].fy[k],q3y=R[2].fy[k],q4y=R[3].fy[k],q5y=R[4].fy[k];
        double q1xx=R[0].fxx[k],q2xx=R[1].fxx[k],q3xx=R[2].fxx[k],q4xx=R[3].fxx[k],q5xx=R[4].fxx[k];
        double q1xy=R[0].fxy[k],q2xy=R[1].fxy[k],q3xy=R[2].fxy[k],q4xy=R[3].fxy[k],q5xy=R[4].fxy[k];
        double q1yy=R[0].fyy[k],q2yy=R[1].fyy[k],q3yy=R[2].fyy[k],q4yy=R[3].fyy[k],q5yy=R[4].fyy[k];
        double sgxx=2.0/3*q1x*q1x+2*q2x*q2x+0.5*q3x*q3x+0.5*q4x*q4x+0.5*q5x*q5x;
        double sgyy=2.0/3*q1y*q1y+2*q2y*q2y+0.5*q3y*q3y+0.5*q4y*q4y+0.5*q5y*q5y;
        double sgxy=2.0/3*q1x*q1y+2*q2x*q2y+0.5*q3x*q3y+0.5*q4x*q4y+0.5*q5x*q5y;
        double sg=sgxx+sgyy;
        double C21=P.c21, C22=P.c22, C24=P.c24;
        nu[5*k]=xi[5*k]-2.0/3*(C21+C24/3)*(q1xx+q1yy)-C22*(4.0/9*q1xx+1.0/9*q1yy-1.0/3*q2yy+1.0/6*q3xy)
          -2.0/3*C24*(2.0/3*q1x*q1x-1.0/3*q1y*q1y+2.0/3*q1*q1xx-1.0/3*q1*q1yy+0.5*q3x*q1y+0.5*q3y*q1x+q2y*q1y+q2*q1yy+q3*q1xy)
          +1.0/3*C24*(sgxx-0.5*sgyy)+2.0/3*C24*q1-2.0/3*C24*(q1xx+q1yy)*sg
          -4.0/3*C24*gradient_hessian_contraction(R,0,k);
        nu[5*k+1]=xi[5*k+1]-2*(C21+C24/3)*(q2xx+q2yy)-C22*(-1.0/3*q1yy+q2yy+0.5*q3xy)
          -2*C24*(2.0/3*q1x*q2x-1.0/3*q1y*q2y+2.0/3*q1*q2xx-1.0/3*q1*q2yy+0.5*q3x*q2y+0.5*q3y*q2x+q2y*q2y+q2*q2yy+q3*q2xy)
          +0.5*C24*sgyy+2*C24*q2-2*C24*(q2xx+q2yy)*sg
          -4.0*C24*gradient_hessian_contraction(R,1,k);
        nu[5*k+2]=xi[5*k+2]-0.5*(C21+C24/3)*(q3xx+q3yy)-0.5*C22*(1.0/3*q1xy+q2xy+0.5*q3xx+0.5*q3yy)
          -0.5*C24*(2.0/3*q1x*q3x-1.0/3*q1y*q3y+2.0/3*q1*q3xx-1.0/3*q1*q3yy+q3x*q3y+q2y*q3y+q2*q3yy+q3*q3xy)
          +0.5*C24*sgxy+0.5*C24*q3-0.5*C24*(q3xx+q3yy)*sg
          -C24*gradient_hessian_contraction(R,2,k);
        nu[5*k+3]=xi[5*k+3]-0.5*(C21+C24/3)*(q4xx+q4yy)-0.5*C22*(0.5*q4xx+0.5*q5xy)
          -0.5*C24*(2.0/3*q1x*q4x-1.0/3*q1y*q4y+2.0/3*q1*q4xx-1.0/3*q1*q4yy+0.5*q3x*q4y+0.5*q3y*q4x+q2y*q4y+q2*q4yy+q3*q4xy)
          +0.5*C24*q4-0.5*C24*(q4xx+q4yy)*sg
          -C24*gradient_hessian_contraction(R,3,k);
        nu[5*k+4]=xi[5*k+4]-0.5*(C21+C24/3)*(q5xx+q5yy)-0.5*C22*(0.5*q4xy+0.5*q5yy)
          -0.5*C24*(2.0/3*q1x*q5x-1.0/3*q1y*q5y+2.0/3*q1*q5xx-1.0/3*q1*q5yy+0.5*q3x*q5y+0.5*q3y*q5x+q2y*q5y+q2*q5yy+q3*q5xy)
          +0.5*C24*q5v-0.5*C24*(q5xx+q5yy)*sg
          -C24*gradient_hessian_contraction(R,4,k);
    }
    return nu;
}

namespace {
struct AD {
    double v;
    double d;
};

static AD ad(double v, double d=0.0) { return {v,d}; }
static AD operator+(AD a, AD b) { return {a.v+b.v, a.d+b.d}; }
static AD operator+(AD a, double b) { return {a.v+b, a.d}; }
static AD operator+(double a, AD b) { return {a+b.v, b.d}; }
static AD operator-(AD a, AD b) { return {a.v-b.v, a.d-b.d}; }
static AD operator-(double a, AD b) { return {a-b.v, -b.d}; }
static AD operator-(AD a) { return {-a.v, -a.d}; }
static AD operator*(AD a, AD b) { return {a.v*b.v, a.d*b.v+a.v*b.d}; }
static AD operator*(double a, AD b) { return {a*b.v, a*b.d}; }
static AD operator/(AD a, AD b) {
    return {a.v/b.v, (a.d*b.v-a.v*b.d)/(b.v*b.v)};
}

static std::array<double,5> quasi_entropy2_hessian_action_point(
    double q1v,double q2v,double q3v,double q4v,double q5v,
    double w1v,double w2v,double w3v,double w4v,double w5v) {
    const AD q1=ad(q1v,w1v), q2=ad(q2v,w2v), q3=ad(q3v,w3v), q4=ad(q4v,w4v), q5=ad(q5v,w5v);

    const AD Q1_11 = 2.0/3.0*q1 + 1.0/3.0;
    const AD Q1_22 = -1.0/3.0*q1 + q2 + 1.0/3.0;
    const AD Q1_33 = -1.0/3.0*q1 - q2 + 1.0/3.0;

    const AD Q2_11 = 1.0/3.0 - 1.0/3.0*q1;
    const AD Q2_22 = 1.0/3.0 + 1.0/6.0*q1 - 0.5*q2;
    const AD Q2_33 = 1.0/3.0 + 1.0/6.0*q1 + 0.5*q2;

    const AD det_Q_1 = Q1_11*Q1_22*Q1_33
        + 0.25*q3*q4*q5
        - 0.25*q4*q4*Q1_22
        - 0.25*q3*q3*Q1_33
        - 0.25*q5*q5*Q1_11;

    const AD det_Q_2 = Q2_11*Q2_22*Q2_33
        - 1.0/32.0*q3*q4*q5
        - 1.0/16.0*q4*q4*Q2_22
        - 1.0/16.0*q3*q3*Q2_33
        - 1.0/16.0*q5*q5*Q2_11;

    const AD xi_l_1 = (2.0/3.0*Q1_22*Q1_33 - 1.0/3.0*Q1_11*Q1_33 - 1.0/3.0*Q1_11*Q1_22
        + 1.0/12.0*q4*q4 + 1.0/12.0*q3*q3 - 1.0/6.0*q5*q5) / det_Q_1;
    const AD xi_l_2 = (Q1_11*Q1_33 - Q1_11*Q1_22 - 0.25*q4*q4 + 0.25*q3*q3) / det_Q_1;
    const AD xi_l_3 = (0.25*q4*q5 - 0.5*q3*Q1_33) / det_Q_1;
    const AD xi_l_4 = (0.25*q3*q5 - 0.5*q4*Q1_22) / det_Q_1;
    const AD xi_l_5 = (0.25*q3*q4 - 0.5*q5*Q1_11) / det_Q_1;

    const AD xi_r_1 = (-1.0/3.0*Q2_22*Q2_33 + 1.0/6.0*Q2_11*Q2_22 + 1.0/6.0*Q2_11*Q2_33
        + 1.0/48.0*q5*q5 - 1.0/96.0*q4*q4 - 1.0/96.0*q3*q3) / det_Q_2;
    const AD xi_r_2 = (-0.5*Q2_11*Q2_33 + 0.5*Q2_11*Q2_22 + 1.0/32.0*q4*q4 - 1.0/32.0*q3*q3) / det_Q_2;
    const AD xi_r_3 = (-1.0/32.0*q4*q5 - 0.125*q3*Q2_33) / det_Q_2;
    const AD xi_r_4 = (-1.0/32.0*q3*q5 - 0.125*q4*Q2_22) / det_Q_2;
    const AD xi_r_5 = (-1.0/32.0*q3*q4 - 0.125*q5*Q2_11) / det_Q_2;

    const std::array<AD,5> g{
        -xi_l_1 - 2.0*xi_r_1,
        -xi_l_2 - 2.0*xi_r_2,
        -xi_l_3 - 2.0*xi_r_3,
        -xi_l_4 - 2.0*xi_r_4,
        -xi_l_5 - 2.0*xi_r_5
    };
    return {g[0].d,g[1].d,g[2].d,g[3].d,g[4].d};
}

static AD gradient_hessian_contraction_ad(
    const std::array<AD,5>& qx,
    const std::array<AD,5>& qy,
    const std::array<AD,5>& qxx,
    const std::array<AD,5>& qxy,
    const std::array<AD,5>& qyy,
    int a) {
    static constexpr double W[5]={2.0/3.0,2.0,0.5,0.5,0.5};
    AD s=ad(0.0);
    for(int b=0;b<5;++b){
        s = s + W[b]*(qx[a]*qx[b]*qxx[b]
                    + qx[a]*qy[b]*qxy[b]
                    + qy[a]*qx[b]*qxy[b]
                    + qy[a]*qy[b]*qyy[b]);
    }
    return s;
}
}

static Vec nu_plus_jvp_basic_periodic(const Vec& q5, const Vec& w5, int n, const PeriodicSpectral2D& D, const ModelParams& P){
    const int N=n*n;
    if((int)q5.size()!=5*N || (int)w5.size()!=5*N) throw std::runtime_error("nu_plus JVP length mismatch");
    auto Q=q_derivs_from_q5(q5,n,D);
    auto Wd=q_derivs_from_q5(w5,n,D);
    Vec out(5*N,0.0);
    for(int k=0;k<N;++k){
        std::array<AD,5> q, qx, qy, qxx, qxy, qyy;
        for(int a=0;a<5;++a){
            q[a]=ad(q5[5*k+a],w5[5*k+a]);
            qx[a]=ad(Q[a].fx[k],Wd[a].fx[k]);
            qy[a]=ad(Q[a].fy[k],Wd[a].fy[k]);
            qxx[a]=ad(Q[a].fxx[k],Wd[a].fxx[k]);
            qxy[a]=ad(Q[a].fxy[k],Wd[a].fxy[k]);
            qyy[a]=ad(Q[a].fyy[k],Wd[a].fyy[k]);
        }

        const auto xi=quasi_entropy2_grad_point(q[0].v,q[1].v,q[2].v,q[3].v,q[4].v);
        const auto xiw=quasi_entropy2_hessian_action_point(
            q[0].v,q[1].v,q[2].v,q[3].v,q[4].v,
            q[0].d,q[1].d,q[2].d,q[3].d,q[4].d);
        std::array<AD,5> xiad;
        for(int a=0;a<5;++a) xiad[a]=ad(xi[a],xiw[a]);

        const AD q1=q[0],q2=q[1],q3=q[2],q4=q[3],q5v=q[4];
        const AD q1x=qx[0],q2x=qx[1],q3x=qx[2],q4x=qx[3],q5x=qx[4];
        const AD q1y=qy[0],q2y=qy[1],q3y=qy[2],q4y=qy[3],q5y=qy[4];
        const AD q1xx=qxx[0],q2xx=qxx[1],q3xx=qxx[2],q4xx=qxx[3],q5xx=qxx[4];
        const AD q1xy=qxy[0],q2xy=qxy[1],q3xy=qxy[2],q4xy=qxy[3],q5xy=qxy[4];
        const AD q1yy=qyy[0],q2yy=qyy[1],q3yy=qyy[2],q4yy=qyy[3],q5yy=qyy[4];

        const AD sgxx=2.0/3.0*q1x*q1x+2.0*q2x*q2x+0.5*q3x*q3x+0.5*q4x*q4x+0.5*q5x*q5x;
        const AD sgyy=2.0/3.0*q1y*q1y+2.0*q2y*q2y+0.5*q3y*q3y+0.5*q4y*q4y+0.5*q5y*q5y;
        const AD sgxy=2.0/3.0*q1x*q1y+2.0*q2x*q2y+0.5*q3x*q3y+0.5*q4x*q4y+0.5*q5x*q5y;
        const AD sg=sgxx+sgyy;
        const double C21=P.c21, C22=P.c22, C24=P.c24;

        const AD nu1=xiad[0]-2.0/3.0*(C21+C24/3.0)*(q1xx+q1yy)-C22*(4.0/9.0*q1xx+1.0/9.0*q1yy-1.0/3.0*q2yy+1.0/6.0*q3xy)
          -2.0/3.0*C24*(2.0/3.0*q1x*q1x-1.0/3.0*q1y*q1y+2.0/3.0*q1*q1xx-1.0/3.0*q1*q1yy+0.5*q3x*q1y+0.5*q3y*q1x+q2y*q1y+q2*q1yy+q3*q1xy)
          +1.0/3.0*C24*(sgxx-0.5*sgyy)+2.0/3.0*C24*q1-2.0/3.0*C24*(q1xx+q1yy)*sg
          -4.0/3.0*C24*gradient_hessian_contraction_ad(qx,qy,qxx,qxy,qyy,0);
        const AD nu2=xiad[1]-2.0*(C21+C24/3.0)*(q2xx+q2yy)-C22*(-1.0/3.0*q1yy+q2yy+0.5*q3xy)
          -2.0*C24*(2.0/3.0*q1x*q2x-1.0/3.0*q1y*q2y+2.0/3.0*q1*q2xx-1.0/3.0*q1*q2yy+0.5*q3x*q2y+0.5*q3y*q2x+q2y*q2y+q2*q2yy+q3*q2xy)
          +0.5*C24*sgyy+2.0*C24*q2-2.0*C24*(q2xx+q2yy)*sg
          -4.0*C24*gradient_hessian_contraction_ad(qx,qy,qxx,qxy,qyy,1);
        const AD nu3=xiad[2]-0.5*(C21+C24/3.0)*(q3xx+q3yy)-0.5*C22*(1.0/3.0*q1xy+q2xy+0.5*q3xx+0.5*q3yy)
          -0.5*C24*(2.0/3.0*q1x*q3x-1.0/3.0*q1y*q3y+2.0/3.0*q1*q3xx-1.0/3.0*q1*q3yy+q3x*q3y+q2y*q3y+q2*q3yy+q3*q3xy)
          +0.5*C24*sgxy+0.5*C24*q3-0.5*C24*(q3xx+q3yy)*sg
          -C24*gradient_hessian_contraction_ad(qx,qy,qxx,qxy,qyy,2);
        const AD nu4=xiad[3]-0.5*(C21+C24/3.0)*(q4xx+q4yy)-0.5*C22*(0.5*q4xx+0.5*q5xy)
          -0.5*C24*(2.0/3.0*q1x*q4x-1.0/3.0*q1y*q4y+2.0/3.0*q1*q4xx-1.0/3.0*q1*q4yy+0.5*q3x*q4y+0.5*q3y*q4x+q2y*q4y+q2*q4yy+q3*q4xy)
          +0.5*C24*q4-0.5*C24*(q4xx+q4yy)*sg
          -C24*gradient_hessian_contraction_ad(qx,qy,qxx,qxy,qyy,3);
        const AD nu5=xiad[4]-0.5*(C21+C24/3.0)*(q5xx+q5yy)-0.5*C22*(0.5*q4xy+0.5*q5yy)
          -0.5*C24*(2.0/3.0*q1x*q5x-1.0/3.0*q1y*q5y+2.0/3.0*q1*q5xx-1.0/3.0*q1*q5yy+0.5*q3x*q5y+0.5*q3y*q5x+q2y*q5y+q2*q5yy+q3*q5xy)
          +0.5*C24*q5v-0.5*C24*(q5xx+q5yy)*sg
          -C24*gradient_hessian_contraction_ad(qx,qy,qxx,qxy,qyy,4);

        out[5*k]=nu1.d;
        out[5*k+1]=nu2.d;
        out[5*k+2]=nu3.d;
        out[5*k+3]=nu4.d;
        out[5*k+4]=nu5.d;
    }
    return out;
}

Vec nu_minus_basic(const Vec& qv, int n, const Derivative2D& D, const ModelParams& P){
    int N=n*n; Vec q5=q_only5(qv,n); auto R=q_derivs_from_q5(q5,n,D); Vec nu(5*N,0.0);
    static constexpr double W[5]={2.0/3.0,2.0,0.5,0.5,0.5};
    for(int k=0;k<N;++k){
        double C=P.c02+P.c24, c24=P.c24; double lap[5]; for(int a=0;a<5;++a) lap[a]=R[a].fxx[k]+R[a].fyy[k];
        double sg=0.0;
        for(int a=0;a<5;++a) sg += W[a]*(R[a].fx[k]*R[a].fx[k]+R[a].fy[k]*R[a].fy[k]);
        for(int a=0;a<5;++a){
            nu[5*k+a]=W[a]*C*q5[5*k+a]-(W[a]/3.0)*c24*lap[a]
              -W[a]*c24*lap[a]*sg-2.0*W[a]*c24*gradient_hessian_contraction(R,a,k);
        }
    }
    return nu;
}

Vec compute_kappa_t_n_projection_periodic(const Vec& qnew, const Vec& qold, const Block5Field& B, int n, const PeriodicSpectral2D& D){
    const int N=n*n;
    if((int)qnew.size()!=8*N || (int)qold.size()!=8*N) throw std::runtime_error("kappa projection state length mismatch");
    if(B.N!=N || (int)B.block.size()!=N) throw std::runtime_error("kappa projection block size mismatch");

    std::array<Vec,3> v;
    for(int comp=0; comp<3; ++comp){
        v[comp].resize(N);
        for(int k=0;k<N;++k) v[comp][k]=qnew[8*k+5+comp];
    }
    std::array<DerivResult,3> vd{D.all(v[0]),D.all(v[1]),D.all(v[2])};

    Vec J(5*N,0.0);
    for(int k=0;k<N;++k){
        auto q=[&](int a){ return qold[8*k+a]; };
        auto Bv=[&](int beta,int alpha){ return M5(B.block[k],beta,alpha); };
        auto dv=[&](int inner,int comp){ return inner==0 ? vd[comp].fx[k] : vd[comp].fy[k]; };
        auto Jq=[&](int a,int inner,int comp){ return q(a)*dv(inner,comp); };
        auto JB=[&](int beta,int alpha,int inner,int comp){ return Bv(beta,alpha)*dv(inner,comp); };

        const double J1 =
            2.0/9.0 * JB(0,0,1,1)
          - 4.0/9.0 * JB(0,0,0,0)
          - 2.0/3.0 * JB(1,0,1,1)
          - 1.0/3.0 * JB(2,0,0,1)
          - 1.0/3.0 * JB(2,0,1,0)
          - 1.0/3.0 * JB(3,0,0,2)
          - 1.0/3.0 * JB(4,0,1,2)
          + 4.0/21.0 * Jq(0,0,0)
          - 2.0/21.0 * Jq(0,1,1)
          - 3.0/7.0  * Jq(2,0,1)
          - 2.0/7.0  * Jq(1,1,1)
          + 4.0/7.0  * Jq(2,1,0)
          - 3.0/7.0  * Jq(3,0,2)
          - 1.0/7.0  * Jq(4,1,2);

        const double J2 =
            2.0/3.0 * JB(0,1,1,1)
          - 4.0/3.0 * JB(0,1,0,0)
          - 2.0     * JB(1,1,1,1)
          -           JB(2,1,0,1)
          -           JB(2,1,1,0)
          -           JB(3,1,0,2)
          -           JB(4,1,1,2)
          - 4.0/7.0 * Jq(1,0,0)
          - 2.0/7.0 * Jq(0,1,1)
          + 5.0/7.0 * Jq(2,0,1)
          + 2.0/7.0 * Jq(1,1,1)
          - 2.0/7.0 * Jq(2,1,0)
          - 5.0/7.0 * Jq(3,0,2)
          -           Jq(4,1,2);

        const double J3 =
            1.0/6.0  * JB(0,2,1,1)
          - 1.0/3.0  * JB(0,2,0,0)
          - 1.0/2.0  * JB(1,2,1,1)
          - 1.0/4.0  * JB(2,2,0,1)
          - 1.0/4.0  * JB(2,2,1,0)
          - 1.0/4.0  * JB(3,2,0,2)
          - 1.0/4.0  * JB(4,2,1,2)
          + 4.0/7.0  * Jq(0,0,1)
          - 3.0/7.0  * Jq(0,1,0)
          - 2.0/7.0  * Jq(1,0,1)
          + 1.0/14.0 * Jq(2,0,0)
          + 5.0/7.0  * Jq(1,1,0)
          + 1.0/14.0 * Jq(2,1,1)
          - 1.0/7.0  * Jq(4,0,2)
          - 1.0/7.0  * Jq(3,1,2);

        const double J4 =
            1.0/6.0  * JB(0,3,1,1)
          - 1.0/3.0  * JB(0,3,0,0)
          - 1.0/2.0  * JB(1,3,1,1)
          - 1.0/4.0  * JB(2,3,0,1)
          - 1.0/4.0  * JB(2,3,1,0)
          - 1.0/4.0  * JB(3,3,0,2)
          - 1.0/4.0  * JB(4,3,1,2)
          + 4.0/7.0  * Jq(0,0,2)
          + 2.0/7.0  * Jq(1,0,2)
          + 1.0/14.0 * Jq(3,0,0)
          - 1.0/7.0  * Jq(4,0,1)
          + 5.0/14.0 * Jq(2,1,2)
          - 1.0/7.0  * Jq(3,1,1)
          + 5.0/14.0 * Jq(4,1,0);

        const double J5 =
            1.0/6.0  * JB(0,4,1,1)
          - 1.0/3.0  * JB(0,4,0,0)
          - 1.0/2.0  * JB(1,4,1,1)
          - 1.0/4.0  * JB(2,4,0,1)
          - 1.0/4.0  * JB(2,4,1,0)
          - 1.0/4.0  * JB(3,4,0,2)
          - 1.0/4.0  * JB(4,4,1,2)
          - 1.0/7.0  * Jq(0,1,2)
          + 5.0/14.0 * Jq(2,0,2)
          + 5.0/14.0 * Jq(3,0,1)
          - 1.0/7.0  * Jq(4,0,0)
          +             Jq(1,1,2)
          - 1.0/7.0  * Jq(3,1,0)
          + 1.0/14.0 * Jq(4,1,1);

        J[5*k]   = 1.5*J1;
        J[5*k+1] = 0.5*J2;
        J[5*k+2] = 2.0*J3;
        J[5*k+3] = 2.0*J4;
        J[5*k+4] = 2.0*J5;
    }
    return J;
}

Vec compute_div_n_mu_s_periodic(const Vec& qold, const Vec& mu, const Block5Field& B, int n, const PeriodicSpectral2D& D){
    const int N=n*n;
    if((int)qold.size()!=8*N) throw std::runtime_error("DivNMuS q_old length mismatch");
    if((int)mu.size()!=5*N) throw std::runtime_error("DivNMuS mu length mismatch");
    if(B.N!=N || (int)B.block.size()!=N) throw std::runtime_error("DivNMuS block size mismatch");

    std::array<Vec,5> qv, qx, qy, muv, mux, muy;
    for(int a=0;a<5;++a){
        qv[a].resize(N);
        muv[a].resize(N);
        for(int k=0;k<N;++k){
            qv[a][k]=qold[8*k+a];
            muv[a][k]=mu[5*k+a];
        }
        auto qd=D.all(qv[a]);
        auto md=D.all(muv[a]);
        qx[a]=std::move(qd.fx);
        qy[a]=std::move(qd.fy);
        mux[a]=std::move(md.fx);
        muy[a]=std::move(md.fy);
    }

    std::array<Vec,25> Bv, Bx, By;
    for(int beta=0; beta<5; ++beta){
        for(int alpha=0; alpha<5; ++alpha){
            const int ba=5*beta+alpha;
            Bv[ba].resize(N);
            for(int k=0;k<N;++k) Bv[ba][k]=M5(B.block[k],beta,alpha);
            auto bd=D.all(Bv[ba]);
            Bx[ba]=std::move(bd.fx);
            By[ba]=std::move(bd.fy);
        }
    }

    Vec h(3*N,0.0);
    for(int k=0;k<N;++k){
        auto Hq=[&](int a,int d,int b){
            const Vec& dq = d==0 ? qx[a] : qy[a];
            const Vec& dm = d==0 ? mux[b] : muy[b];
            return qv[a][k]*dm[k] + muv[b][k]*dq[k];
        };
        auto HB=[&](int beta,int alpha,int d){
            const int ba=5*beta+alpha;
            const Vec& dB = d==0 ? Bx[ba] : By[ba];
            const Vec& dm = d==0 ? mux[alpha] : muy[alpha];
            return Bv[ba][k]*dm[k] + muv[alpha][k]*dB[k];
        };
        auto sumHB=[&](int beta,int d){
            double s=0.0;
            for(int alpha=0; alpha<5; ++alpha) s += HB(beta,alpha,d);
            return s;
        };

        h[3*k] =
            2.0/7.0 * Hq(0,0,0)
          - 2.0/7.0 * Hq(1,0,1)
          + 6.0/7.0 * Hq(2,1,0)
          - 6.0/7.0 * Hq(0,1,2)
          - 1.0/7.0 * Hq(2,1,1)
          + 1.0/7.0 * Hq(2,0,2)
          +10.0/7.0 * Hq(1,1,2)
          + 1.0/7.0 * Hq(3,0,3)
          + 5.0/7.0 * Hq(4,1,3)
          - 2.0/7.0 * Hq(4,0,4)
          - 2.0/7.0 * Hq(3,1,4)
          - 2.0/3.0 * sumHB(0,0)
          - 1.0/2.0 * sumHB(2,1);

        h[3*k+1] =
           -1.0/7.0  * Hq(0,1,0)
          - 9.0/14.0 * Hq(2,0,0)
          - 3.0/7.0  * Hq(1,1,0)
          - 1.0/7.0  * Hq(0,1,1)
          + 8.0/7.0  * Hq(0,0,2)
          + 5.0/14.0 * Hq(2,0,1)
          + 1.0/7.0  * Hq(1,1,1)
          - 4.0/7.0  * Hq(1,0,2)
          + 1.0/7.0  * Hq(2,1,2)
          - 2.0/7.0  * Hq(4,0,3)
          - 2.0/7.0  * Hq(3,1,3)
          + 5.0/7.0  * Hq(3,0,4)
          + 1.0/7.0  * Hq(4,1,4)
          + 1.0/3.0  * sumHB(0,1)
          -             sumHB(1,1)
          - 1.0/2.0  * sumHB(2,0);

        h[3*k+2] =
            8.0/7.0  * Hq(0,0,3)
          - 9.0/14.0 * Hq(3,0,0)
          - 5.0/14.0 * Hq(3,0,1)
          + 4.0/7.0  * Hq(1,0,3)
          - 3.0/14.0 * Hq(4,1,0)
          - 2.0/7.0  * Hq(0,1,4)
          - 1.0/2.0  * Hq(4,1,1)
          - 2.0/7.0  * Hq(4,0,2)
          - 2.0/7.0  * Hq(3,1,2)
          + 5.0/7.0  * Hq(2,1,3)
          + 5.0/7.0  * Hq(2,0,4)
          + 2.0       * Hq(1,1,4)
          - 1.0/2.0  * sumHB(3,0)
          - 1.0/2.0  * sumHB(4,1);
    }
    return h;
}

Vec compute_div_kappa_m4_periodic(const Vec& qnew, const Vec& qold, const Block5Field& B, int n, const PeriodicSpectral2D& D){
    const int N=n*n;
    if((int)qnew.size()!=8*N || (int)qold.size()!=8*N) throw std::runtime_error("DivKappaM4 state length mismatch");
    if(B.N!=N || (int)B.block.size()!=N) throw std::runtime_error("DivKappaM4 block size mismatch");

    std::array<Vec,5> qv, qx, qy;
    for(int a=0;a<5;++a){
        qv[a].resize(N);
        for(int k=0;k<N;++k) qv[a][k]=qold[8*k+a];
        auto qd=D.all(qv[a]);
        qx[a]=std::move(qd.fx);
        qy[a]=std::move(qd.fy);
    }

    std::array<Vec,3> vx, vy, vxx, vxy, vyy;
    for(int comp=0; comp<3; ++comp){
        Vec field(N);
        for(int k=0;k<N;++k) field[k]=qnew[8*k+5+comp];
        auto vd=D.all(field);
        vx[comp]=std::move(vd.fx);
        vy[comp]=std::move(vd.fy);
        vxx[comp]=std::move(vd.fxx);
        vxy[comp]=std::move(vd.fxy);
        vyy[comp]=std::move(vd.fyy);
    }

    std::array<Vec,25> Bv, Bx, By;
    for(int alpha=0; alpha<5; ++alpha){
        for(int beta=0; beta<5; ++beta){
            const int ab=5*alpha+beta;
            Bv[ab].resize(N);
            for(int k=0;k<N;++k) Bv[ab][k]=M5(B.block[k],alpha,beta);
            auto bd=D.all(Bv[ab]);
            Bx[ab]=std::move(bd.fx);
            By[ab]=std::move(bd.fy);
        }
    }

    Vec g(3*N,0.0);
    for(int k=0;k<N;++k){
        auto d1=[&](int d,const Vec& fx,const Vec& fy){ return d==0 ? fx[k] : fy[k]; };
        auto d2=[&](int outer,int inner,int comp){
            if(outer==0 && inner==0) return vxx[comp][k];
            if(outer==1 && inner==1) return vyy[comp][k];
            return vxy[comp][k];
        };
        auto GV=[&](int outer,int inner,int comp){ return d2(outer,inner,comp); };
        auto Gq=[&](int a,int outer,int inner,int comp){
            return qv[a][k]*d2(outer,inner,comp)
                 + d1(outer,qx[a],qy[a])*d1(inner,vx[comp],vy[comp]);
        };
        auto GB=[&](int alpha,int beta,int outer,int inner,int comp){
            const int ab=5*alpha+beta;
            return Bv[ab][k]*d2(outer,inner,comp)
                 + d1(outer,Bx[ab],By[ab])*d1(inner,vx[comp],vy[comp]);
        };

        g[3*k] =
            1.0/5.0  * GV(0,0,0)
          + 1.0/15.0 * GV(1,0,1)
          + 1.0/15.0 * GV(0,1,1)
          + 1.0/15.0 * GV(1,1,0)
          + 4.0/7.0  * Gq(0,0,0,0)
          + 1.0/21.0 * Gq(0,1,0,1)
          + 1.0/21.0 * Gq(0,0,1,1)
          + 1.0/21.0 * Gq(0,1,1,0)
          + 3.0/14.0 * Gq(2,0,0,1)
          + 1.0/7.0  * Gq(1,1,0,1)
          + 3.0/14.0 * Gq(2,1,0,0)
          + 1.0/7.0  * Gq(1,0,1,1)
          + 3.0/14.0 * Gq(2,0,1,0)
          + 1.0/7.0  * Gq(1,1,1,0)
          + 3.0/14.0 * Gq(3,0,0,2)
          + 3.0/14.0 * Gq(2,1,1,1)
          + 1.0/14.0 * Gq(4,1,0,2)
          + 1.0/14.0 * Gq(4,0,1,2)
          + 1.0/14.0 * Gq(3,1,1,2)
          + 4.0/9.0  * GB(0,0,0,0,0)
          - 2.0/9.0  * GB(0,0,0,1,1)
          + 1.0/3.0  * GB(0,2,1,0,0)
          - 1.0/6.0  * GB(0,2,1,1,1)
          + 2.0/3.0  * GB(1,0,0,1,1)
          + 1.0/2.0  * GB(1,2,1,1,1)
          + 1.0/3.0  * GB(2,0,0,0,1)
          + 1.0/3.0  * GB(2,0,0,1,0)
          + 1.0/4.0  * GB(2,2,1,0,1)
          + 1.0/4.0  * GB(2,2,1,1,0)
          + 1.0/3.0  * GB(3,0,0,0,2)
          + 1.0/4.0  * GB(3,2,1,0,2)
          + 1.0/3.0  * GB(4,0,0,1,2)
          + 1.0/4.0  * GB(4,2,1,1,2);

        g[3*k+1] =
            1.0/15.0 * GV(0,0,1)
          + 1.0/15.0 * GV(1,0,0)
          + 1.0/15.0 * GV(0,1,0)
          + 1.0/5.0  * GV(1,1,1)
          + 1.0/21.0 * Gq(0,0,0,1)
          + 1.0/21.0 * Gq(0,1,0,0)
          + 1.0/21.0 * Gq(0,0,1,0)
          + 1.0/7.0  * Gq(1,0,0,1)
          + 3.0/14.0 * Gq(2,0,0,0)
          + 1.0/7.0  * Gq(1,1,0,0)
          + 1.0/7.0  * Gq(1,0,1,0)
          - 2.0/7.0  * Gq(0,1,1,1)
          + 3.0/14.0 * Gq(2,1,0,1)
          + 3.0/14.0 * Gq(2,0,1,1)
          + 6.0/7.0  * Gq(1,1,1,1)
          + 3.0/14.0 * Gq(2,1,1,0)
          + 1.0/14.0 * Gq(4,0,0,2)
          + 1.0/14.0 * Gq(3,1,0,2)
          + 1.0/14.0 * Gq(3,0,1,2)
          + 3.0/14.0 * Gq(4,1,1,2)
          - 2.0/9.0  * GB(0,0,1,0,0)
          + 2.0/3.0  * GB(0,1,1,0,0)
          + 1.0/3.0  * GB(0,2,0,0,0)
          + 1.0/9.0  * GB(0,0,1,1,1)
          - 1.0/3.0  * GB(0,1,1,1,1)
          - 1.0/6.0  * GB(0,2,0,1,1)
          - 1.0/3.0  * GB(1,0,1,1,1)
          +             GB(1,1,1,1,1)
          + 1.0/2.0  * GB(1,2,0,1,1)
          - 1.0/6.0  * GB(2,0,1,0,1)
          - 1.0/6.0  * GB(2,0,1,1,0)
          + 1.0/2.0  * GB(2,1,1,0,1)
          + 1.0/2.0  * GB(2,1,1,1,0)
          + 1.0/4.0  * GB(2,2,0,0,1)
          + 1.0/4.0  * GB(2,2,0,1,0)
          - 1.0/6.0  * GB(3,0,1,0,2)
          + 1.0/2.0  * GB(3,1,1,0,2)
          + 1.0/4.0  * GB(3,2,0,0,2)
          - 1.0/6.0  * GB(4,0,1,1,2)
          + 1.0/2.0  * GB(4,1,1,1,2)
          + 1.0/4.0  * GB(4,2,0,1,2);

        g[3*k+2] =
            1.0/15.0 * GV(0,0,2)
          + 1.0/15.0 * GV(1,1,2)
          + 1.0/21.0 * Gq(0,0,0,2)
          - 1.0/7.0  * Gq(1,0,0,2)
          + 3.0/14.0 * Gq(3,0,0,0)
          - 2.0/21.0 * Gq(0,1,1,2)
          + 1.0/14.0 * Gq(4,0,0,1)
          + 1.0/14.0 * Gq(2,1,0,2)
          + 1.0/14.0 * Gq(3,1,0,1)
          + 1.0/14.0 * Gq(4,1,0,0)
          + 1.0/14.0 * Gq(2,0,1,2)
          + 1.0/14.0 * Gq(3,0,1,1)
          + 1.0/14.0 * Gq(4,0,1,0)
          + 1.0/14.0 * Gq(3,1,1,0)
          + 3.0/14.0 * Gq(4,1,1,1)
          + 1.0/3.0  * GB(0,3,0,0,0)
          - 1.0/6.0  * GB(0,3,0,1,1)
          + 1.0/3.0  * GB(0,4,1,0,0)
          - 1.0/6.0  * GB(0,4,1,1,1)
          + 1.0/2.0  * GB(1,3,0,1,1)
          + 1.0/2.0  * GB(1,4,1,1,1)
          + 1.0/4.0  * GB(2,3,0,0,1)
          + 1.0/4.0  * GB(2,3,0,1,0)
          + 1.0/4.0  * GB(2,4,1,0,1)
          + 1.0/4.0  * GB(2,4,1,1,0)
          + 1.0/4.0  * GB(3,3,0,0,2)
          + 1.0/4.0  * GB(3,4,1,0,2)
          + 1.0/4.0  * GB(4,3,0,1,2)
          + 1.0/4.0  * GB(4,4,1,1,2);
    }
    return g;
}

Vec compute_b_left_periodic(const Vec& qnew, const Vec& qold, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P){
    const int N=n*n;
    if((int)qnew.size()!=8*N || (int)qold.size()!=8*N) throw std::runtime_error("b_left state length mismatch");
    Vec b(8*N,0.0);

    const Vec q5new=q_only5(qnew,n);
    const Vec nu_p=nu_plus_basic(q5new,n,D,P);
    Vec Mnu;
    block5_matvec(M,nu_p,Mnu);
    const Vec compQ=compute_kappa_t_n_projection_periodic(qnew,qold,m4P,n,D);
    const Vec compV1=compute_div_n_mu_s_periodic(qold,nu_p,m4P,n,D);
    const Vec compV2=compute_div_kappa_m4_periodic(qnew,qold,Q4,n,D);

    std::array<DerivResult,5> qd;
    for(int a=0;a<5;++a){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=qold[8*k+a];
        qd[a]=D.all(f);
    }

    std::array<DerivResult,3> vd;
    for(int comp=0; comp<3; ++comp){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=qnew[8*k+5+comp];
        vd[comp]=D.all(f);
    }

    for(int k=0;k<N;++k){
        const double v1new=qnew[8*k+5];
        const double v2new=qnew[8*k+6];
        for(int a=0;a<5;++a){
            b[8*k+a] = qnew[8*k+a] + dt*Mnu[5*k+a] - dt*compQ[5*k+a]
                     + dt*(v1new*qd[a].fx[k] + v2new*qd[a].fy[k]);
        }

        double qx_nu=0.0, qy_nu=0.0;
        for(int a=0;a<5;++a){
            qx_nu += qd[a].fx[k]*nu_p[5*k+a];
            qy_nu += qd[a].fy[k]*nu_p[5*k+a];
        }

        const double v1old=qold[8*k+5];
        const double v2old=qold[8*k+6];
        b[8*k+5] = P.rhos*qnew[8*k+5] - dt*(compV1[3*k] + compV2[3*k])
                 + dt*P.rhos*(v1old*vd[0].fx[k] + v2old*vd[0].fy[k])
                 - 2.0*dt*P.eta*(2.0*vd[0].fxx[k] + vd[0].fyy[k] + vd[1].fxy[k])
                 - dt*qx_nu;
        b[8*k+6] = P.rhos*qnew[8*k+6] - dt*(compV1[3*k+1] + compV2[3*k+1])
                 + dt*P.rhos*(v1old*vd[1].fx[k] + v2old*vd[1].fy[k])
                 - 2.0*dt*P.eta*(vd[1].fxx[k] + 2.0*vd[1].fyy[k] + vd[0].fxy[k])
                 - dt*qy_nu;
        b[8*k+7] = P.rhos*qnew[8*k+7] - dt*(compV1[3*k+2] + compV2[3*k+2])
                 + dt*P.rhos*(v1old*vd[2].fx[k] + v2old*vd[2].fy[k])
                 - 2.0*dt*P.eta*(vd[2].fxx[k] + vd[2].fyy[k]);
    }
    return b;
}

Vec compute_b_right_periodic(const Vec& qold, const Vec& p, const Block5Field& M, const Block5Field& m4P, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P){
    const int N=n*n;
    if((int)qold.size()!=8*N) throw std::runtime_error("b_right state length mismatch");
    if((int)p.size()!=N) throw std::runtime_error("b_right pressure length mismatch");
    Vec b(8*N,0.0);

    const Vec nu_m=nu_minus_basic(qold,n,D,P);
    Vec Mnu;
    block5_matvec(M,nu_m,Mnu);
    const Vec divN=compute_div_n_mu_s_periodic(qold,nu_m,m4P,n,D);
    const DerivResult pd=D.all(p);

    std::array<DerivResult,5> qd;
    for(int a=0;a<5;++a){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=qold[8*k+a];
        qd[a]=D.all(f);
    }

    for(int k=0;k<N;++k){
        for(int a=0;a<5;++a){
            b[8*k+a] = qold[8*k+a] + dt*Mnu[5*k+a];
        }

        double qx_nu=0.0, qy_nu=0.0;
        for(int a=0;a<5;++a){
            qx_nu += qd[a].fx[k]*nu_m[5*k+a];
            qy_nu += qd[a].fy[k]*nu_m[5*k+a];
        }

        b[8*k+5] = P.rhos*qold[8*k+5] - dt*pd.fx[k] - dt*divN[3*k] - dt*qx_nu;
        b[8*k+6] = P.rhos*qold[8*k+6] - dt*pd.fy[k] - dt*divN[3*k+1] - dt*qy_nu;
        b[8*k+7] = P.rhos*qold[8*k+7] - dt*divN[3*k+2];
    }
    return b;
}

Vec compute_full_residual_periodic(const Vec& qnew, const Vec& qold, const Vec& p, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P){
    Vec left=compute_b_left_periodic(qnew,qold,M,m4P,Q4,n,D,dt,P);
    const Vec right=compute_b_right_periodic(qold,p,M,m4P,n,D,dt,P);
    for(size_t i=0;i<left.size();++i) left[i]-=right[i];
    return left;
}

Vec analytic_jacobi_g_periodic(const Vec& w, const Vec& qnew, const Vec& qold, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P){
    const int N=n*n;
    if((int)w.size()!=8*N || (int)qnew.size()!=8*N || (int)qold.size()!=8*N) throw std::runtime_error("analytic Jacobi_G state length mismatch");
    if(M.N!=N || m4P.N!=N || Q4.N!=N) throw std::runtime_error("analytic Jacobi_G block size mismatch");

    Vec q5new(5*N), w5(5*N);
    for(int k=0;k<N;++k){
        for(int a=0;a<5;++a){
            q5new[5*k+a]=qnew[8*k+a];
            w5[5*k+a]=w[8*k+a];
        }
    }

    const Vec partial_mu=nu_plus_jvp_basic_periodic(q5new,w5,n,D,P);
    Vec M_partial_mu;
    block5_matvec(M,partial_mu,M_partial_mu);
    const Vec KappaN=compute_kappa_t_n_projection_periodic(w,qold,m4P,n,D);
    const Vec DivNmu=compute_div_n_mu_s_periodic(qold,partial_mu,m4P,n,D);
    const Vec DivKappaM=compute_div_kappa_m4_periodic(w,qold,Q4,n,D);

    std::array<DerivResult,5> qd_old;
    for(int a=0;a<5;++a){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=qold[8*k+a];
        qd_old[a]=D.all(f);
    }

    std::array<DerivResult,3> wd_v;
    for(int comp=0; comp<3; ++comp){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=w[8*k+5+comp];
        wd_v[comp]=D.all(f);
    }

    Vec JG(8*N,0.0);
    for(int k=0;k<N;++k){
        const double wv1=w[8*k+5];
        const double wv2=w[8*k+6];
        const double wv3=w[8*k+7];
        const double v1old=qold[8*k+5];
        const double v2old=qold[8*k+6];

        for(int a=0;a<5;++a){
            JG[8*k+a] = w[8*k+a] + dt*M_partial_mu[5*k+a] - dt*KappaN[5*k+a]
                       + dt*(wv1*qd_old[a].fx[k] + wv2*qd_old[a].fy[k]);
        }

        double qx_partial_mu=0.0, qy_partial_mu=0.0;
        for(int a=0;a<5;++a){
            qx_partial_mu += qd_old[a].fx[k]*partial_mu[5*k+a];
            qy_partial_mu += qd_old[a].fy[k]*partial_mu[5*k+a];
        }

        JG[8*k+5] = P.rhos*wv1
                  + dt*P.rhos*(v1old*wd_v[0].fx[k] + v2old*wd_v[0].fy[k])
                  - dt*DivNmu[3*k]
                  - 2.0*dt*P.eta*(2.0*wd_v[0].fxx[k] + wd_v[1].fxy[k] + wd_v[0].fyy[k])
                  - dt*DivKappaM[3*k]
                  - dt*qx_partial_mu;
        JG[8*k+6] = P.rhos*wv2
                  + dt*P.rhos*(v1old*wd_v[1].fx[k] + v2old*wd_v[1].fy[k])
                  - dt*DivNmu[3*k+1]
                  - 2.0*dt*P.eta*(wd_v[1].fxx[k] + wd_v[0].fxy[k] + 2.0*wd_v[1].fyy[k])
                  - dt*DivKappaM[3*k+1]
                  - dt*qy_partial_mu;
        JG[8*k+7] = P.rhos*wv3
                  + dt*P.rhos*(v1old*wd_v[2].fx[k] + v2old*wd_v[2].fy[k])
                  - dt*DivNmu[3*k+2]
                  - 2.0*dt*P.eta*(wd_v[2].fxx[k] + wd_v[2].fyy[k])
                  - dt*DivKappaM[3*k+2];
    }
    return JG;
}

PeriodicEnergyComponents total_energy_periodic_from_derivatives(const Vec& qv, const Vec& qx, const Vec& qy, int n, double Length, const ModelParams& P){
    const int N=n*n;
    if((int)qv.size()!=8*N || (int)qx.size()!=8*N || (int)qy.size()!=8*N) throw std::runtime_error("periodic energy state/derivative length mismatch");

    PeriodicEnergyComponents E;
    for(int k=0;k<N;++k){
        const double q1=qv[8*k], q2=qv[8*k+1], q3=qv[8*k+2], q4=qv[8*k+3], q5=qv[8*k+4];
        const double v1=qv[8*k+5], v2=qv[8*k+6], v3=qv[8*k+7];
        const double q1x=qx[8*k], q2x=qx[8*k+1], q3x=qx[8*k+2], q4x=qx[8*k+3], q5x=qx[8*k+4];
        const double q1y=qy[8*k], q2y=qy[8*k+1], q3y=qy[8*k+2], q4y=qy[8*k+3], q5y=qy[8*k+4];

        const double gradient_xx = 2.0/3.0*q1x*q1x + 2.0*q2x*q2x + 0.5*q3x*q3x + 0.5*q4x*q4x + 0.5*q5x*q5x;
        const double gradient_yy = 2.0/3.0*q1y*q1y + 2.0*q2y*q2y + 0.5*q3y*q3y + 0.5*q4y*q4y + 0.5*q5y*q5y;
        const double gradient_xy = 2.0/3.0*q1x*q1y + 2.0*q2x*q2y + 0.5*q3x*q3y + 0.5*q4x*q4y + 0.5*q5x*q5y;
        const double norm_q = 2.0/3.0*q1*q1 + 2.0*q2*q2 + 0.5*q3*q3 + 0.5*q4*q4 + 0.5*q5*q5;

        const double kinetic = 0.5*P.rhos*(v1*v1 + v2*v2 + v3*v3);
        const double entropy = quasi_entropy2_point(q1,q2,q3,q4,q5);
        const double bulk = -0.5*P.c02*norm_q;
        const double elastic_c21 = 0.5*P.c21*(gradient_xx + gradient_yy);
        const double elastic_c22 = 0.5*P.c22*(
            4.0/9.0*q1x*q1x
          + 0.25*q3x*q3x
          + 0.25*q4x*q4x
          + 2.0/3.0*q1x*q3y
          - 1.0/3.0*q3x*q1y
          + q3x*q2y
          + 0.5*q4x*q5y
          + 0.25*q3y*q3y
          + 1.0/9.0*q1y*q1y
          - 2.0/3.0*q1y*q2y
          + q2y*q2y
          + 0.25*q5y*q5y);
        const double elastic_c24 = 0.5*P.c24*(2.0/3.0*q1*gradient_xx - 1.0/3.0*q1*gradient_yy + q2*gradient_yy + q3*gradient_xy);

        E.kinetic += kinetic;
        E.entropy += entropy;
        E.bulk += bulk;
        E.elastic_c21 += elastic_c21;
        E.elastic_c22 += elastic_c22;
        E.elastic_c24 += elastic_c24;
    }

    const double weight=(Length/n)*(Length/n);
    E.kinetic *= weight;
    E.entropy *= weight;
    E.bulk *= weight;
    E.elastic_c21 *= weight;
    E.elastic_c22 *= weight;
    E.elastic_c24 *= weight;
    E.total = E.kinetic + E.entropy + E.bulk + E.elastic_c21 + E.elastic_c22 + E.elastic_c24;
    return E;
}

PeriodicEnergyComponents total_energy_periodic(const Vec& qv, int n, const PeriodicSpectral2D& D, const ModelParams& P){
    const int N=n*n;
    if((int)qv.size()!=8*N) throw std::runtime_error("periodic energy state length mismatch");
    Vec qx(8*N,0.0), qy(8*N,0.0);
    for(int a=0;a<8;++a){
        Vec f(N);
        for(int k=0;k<N;++k) f[k]=qv[8*k+a];
        const auto d=D.all(f);
        for(int k=0;k<N;++k){
            qx[8*k+a]=d.fx[k];
            qy[8*k+a]=d.fy[k];
        }
    }
    return total_energy_periodic_from_derivatives(qv,qx,qy,n,D.Length,P);
}

static Vec compute_full_residual_periodic_with_bright(const Vec& qnew, const Vec& qold, const Vec& b_right, const Block5Field& M, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P){
    Vec r=compute_b_left_periodic(qnew,qold,M,m4P,Q4,n,D,dt,P);
    if(r.size()!=b_right.size()) throw std::runtime_error("periodic residual b_right length mismatch");
    for(size_t i=0;i<r.size();++i) r[i]-=b_right[i];
    return r;
}

static Vec apply_periodic_full_preconditioner(const Vec& z, const Block5Field& M_inv, int n, double rhos){
    const int N=n*n;
    if((int)z.size()!=8*N) throw std::runtime_error("periodic full preconditioner vector length mismatch");
    if(M_inv.N!=N || (int)M_inv.block.size()!=N) throw std::runtime_error("periodic full preconditioner block size mismatch");
    Vec out=z;
    for(int k=0;k<N;++k){
        for(int i=0;i<5;++i){
            double s=0.0;
            for(int j=0;j<5;++j) s += M5(M_inv.block[k],i,j)*z[8*k+j];
            out[8*k+i]=s;
        }
        out[8*k+5]=z[8*k+5]/rhos;
        out[8*k+6]=z[8*k+6]/rhos;
        out[8*k+7]=z[8*k+7]/rhos;
    }
    return out;
}

PeriodicFullStepResult step_periodic_full_newton(const Vec& qold, const Vec& pold, const Block5Field& M, const Block5Field& M_inv, const Block5Field& m4P, const Block5Field& Q4, int n, const PeriodicSpectral2D& D, double dt, const ModelParams& P, const SolverParams& S){
    const int N=n*n;
    if((int)qold.size()!=8*N) throw std::runtime_error("periodic full Newton qold length mismatch");
    if((int)pold.size()!=N) throw std::runtime_error("periodic full Newton pressure length mismatch");

    PeriodicFullStepResult out;
    Vec q=qold;
    const Vec b_right=compute_b_right_periodic(qold,pold,M,m4P,n,D,dt,P);

    auto residual=[&](const Vec& state){
        return compute_full_residual_periodic_with_bright(state,qold,b_right,M,m4P,Q4,n,D,dt,P);
    };

    const Vec r0=residual(q);
    const double n0=norm2(r0);
    out.initial_residual_norm=n0;
    out.final_residual_norm=n0;
    auto newton_relative_residual = [&](double nr) {
        if(nr <= S.newton_abs_tol || n0 == 0.0) return 0.0;
        return nr / n0;
    };
    out.final_relative_residual=newton_relative_residual(n0);
    auto newton_converged = [&](double nr) {
        const bool abs_ok = (S.newton_abs_tol > 0.0 && nr <= S.newton_abs_tol);
        const bool rel_ok = newton_relative_residual(nr) <= S.newton_tol;
        return abs_ok || rel_ok;
    };
    out.converged=newton_converged(n0);

    if(!out.converged){
        for(int it=1; it<=S.newton_max; ++it){
            out.newton_iter=it;
            const Vec r=residual(q);
            const double nr=norm2(r);
            out.final_residual_norm=nr;
            out.final_relative_residual=newton_relative_residual(nr);
            if(newton_converged(nr)){
                out.converged=true;
                break;
            }

            auto A=[&](const Vec& v){
                return analytic_jacobi_g_periodic(v,q,qold,M,m4P,Q4,n,D,dt,P);
            };
            auto Prec=[&](const Vec& z){
                return apply_periodic_full_preconditioner(z,M_inv,n,P.rhos);
            };

            GMRESOptions go;
            go.max_iter=(S.gmres_max>0 ? S.gmres_max : 8*N);
            go.restart=0;
            go.tol=S.gmres_tol;
            go.verbose=S.verbose;
            const GMRESResult gr=gmres(A,r,go,Prec);
            out.gmres_iter += gr.iterations;
            out.gmres_converged = gr.converged;
            out.last_gmres_relres = gr.relres;
            if(S.verbose){
                std::cerr << "periodic full Newton iter " << it
                          << " gmres_converged=" << gr.converged
                          << " gmres_relres=" << gr.relres << "\n";
            }
            if(!gr.converged){
                out.converged=false;
                out.failure_reason = "gmres_failed";
                break;
            }

            Vec w=gr.x;
            double alpha=1.0;
            bool accepted=false;
            while(alpha>=1e-12){
                Vec cand=add(q,w,1.0,-alpha);
                if(quasi_entropy2_admissible_state(cand,n)){
                    q=std::move(cand);
                    accepted=true;
                    break;
                }
                alpha*=0.5;
            }
            if(!accepted){
                out.converged=false;
                out.failure_reason = "line_search_failed_admissibility";
                break;
            }

            const Vec r_after=residual(q);
            const double nr_after=norm2(r_after);
            out.final_residual_norm=nr_after;
            out.final_relative_residual=newton_relative_residual(nr_after);
            if(newton_converged(nr_after)){
                out.converged=true;
                break;
            }
        }
    }

    out.q_tilde=q;
    out.qnew=q;
    out.pnew=pold;
    pressure_project_periodic(out.qnew,out.pnew,n,D,dt,P.rhos);
    return out;
}

void pressure_project_periodic(Vec& qv, Vec& p, int n, const PeriodicSpectral2D& D, double dt, double rhos){
    int N=n*n; Vec v1(N),v2(N); for(int k=0;k<N;++k){v1[k]=qv[8*k+5]; v2[k]=qv[8*k+6];}
    Vec div=add(D.dx(v1),D.dy(v2)); for(double& x:div) x*=rhos/dt; Vec phi=D.poisson_zero_mean(div); Vec phix=D.dx(phi), phiy=D.dy(phi); double mean=0;
    for(int k=0;k<N;++k){ p[k]+=phi[k]; mean+=p[k]; qv[8*k+5]-=dt/rhos*phix[k]; qv[8*k+6]-=dt/rhos*phiy[k]; } mean/=N; for(double& pp:p) pp-=mean;
}
}
