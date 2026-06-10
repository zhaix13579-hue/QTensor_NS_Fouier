#include "derivatives.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
#include <fftw3.h>
#endif

namespace be {
static constexpr double PI = 3.141592653589793238462643383279502884;
static int idx(int i,int j,int n){ return i*n+j; } // row i=y, col j=x

Vec Derivative2D::poisson_zero_mean(const Vec& rhs) const {
    (void)rhs;
    throw std::runtime_error("poisson_zero_mean not implemented for this derivative class");
}

#if !defined(BE_HAVE_FFTW) || !BE_HAVE_FFTW
static std::vector<std::complex<double>> dft2_naive(const Vec& f,int n,bool inverse){
    std::vector<std::complex<double>> F(n*n);
    const double sign=inverse?1.0:-1.0;
    for(int u=0;u<n;++u) for(int v=0;v<n;++v){
        std::complex<double> s=0.0;
        for(int y=0;y<n;++y) for(int x=0;x<n;++x){
            double ang=2*PI*((double)u*y/n + (double)v*x/n);
            s += f[idx(y,x,n)]*std::complex<double>(std::cos(sign*ang), std::sin(sign*ang));
        }
        if(inverse) s/=(double)(n*n);
        F[idx(u,v,n)]=s;
    }
    return F;
}

static Vec idft2_real_naive(const std::vector<std::complex<double>>& F,int n){
    Vec f(n*n,0.0);
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        std::complex<double> s=0.0;
        for(int u=0;u<n;++u) for(int v=0;v<n;++v){
            double ang=2*PI*((double)u*y/n + (double)v*x/n);
            s += F[idx(u,v,n)]*std::complex<double>(std::cos(ang), std::sin(ang));
        }
        f[idx(y,x,n)]=s.real()/(double)(n*n);
    }
    return f;
}
#endif

struct PeriodicSpectral2DImpl {
    explicit PeriodicSpectral2DImpl(int n_) : n(n_) {
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
        const int N=n*n;
        in.resize(N);
        out.resize(N);
        forward_plan = fftw_plan_dft_2d(
            n,n,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()),
            FFTW_FORWARD, FFTW_MEASURE);
        backward_plan = fftw_plan_dft_2d(
            n,n,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()),
            FFTW_BACKWARD, FFTW_MEASURE);
        if(!forward_plan || !backward_plan) throw std::runtime_error("failed to create FFTW plans");
#else
        if(n>8) {
            throw std::runtime_error("FFTW3 backend is required for PeriodicSpectral2D with n>8; naive fallback is allowed only for n<=8");
        }
#endif
    }

    ~PeriodicSpectral2DImpl() {
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
        if(forward_plan) fftw_destroy_plan(forward_plan);
        if(backward_plan) fftw_destroy_plan(backward_plan);
#endif
    }

    std::vector<std::complex<double>> forward_real(const Vec& f) {
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
        const int N=n*n;
        for(int i=0;i<N;++i) in[i]=std::complex<double>(f[i],0.0);
        fftw_execute_dft(forward_plan,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()));
        return out;
#else
        return dft2_naive(f,n,false);
#endif
    }

    Vec inverse_real(const std::vector<std::complex<double>>& F) {
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
        const int N=n*n;
        for(int i=0;i<N;++i) in[i]=F[i];
        fftw_execute_dft(backward_plan,
            reinterpret_cast<fftw_complex*>(in.data()),
            reinterpret_cast<fftw_complex*>(out.data()));
        Vec f(N,0.0);
        const double scale=1.0/static_cast<double>(N);
        for(int i=0;i<N;++i) f[i]=out[i].real()*scale;
        return f;
#else
        return idft2_real_naive(F,n);
#endif
    }

    const char* backend_name() const {
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
        return "fftw";
#else
        return "naive";
#endif
    }

    int n;
#if defined(BE_HAVE_FFTW) && BE_HAVE_FFTW
    std::vector<std::complex<double>> in;
    std::vector<std::complex<double>> out;
    fftw_plan forward_plan=nullptr;
    fftw_plan backward_plan=nullptr;
#endif
};

PeriodicSpectral2D::PeriodicSpectral2D(int n_, double L)
    : Derivative2D(n_,L), impl_(std::make_unique<PeriodicSpectral2DImpl>(n_)) {
    kx_.resize(n);
    ky_.resize(n);
    for(int m=0;m<n;++m){
        int kk=(m < (n+1)/2)?m:(m-n);
        kx_[m]=2*PI*kk/L;
        ky_[m]=kx_[m];
    }
}

PeriodicSpectral2D::~PeriodicSpectral2D() = default;

DerivResult PeriodicSpectral2D::all(const Vec& f) const{
    if((int)f.size()!=n*n) throw std::runtime_error("PeriodicSpectral2D size mismatch");
    auto F=impl_->forward_real(f);
    std::vector<std::complex<double>> Fx(F.size()),Fy(F.size()),Fxx(F.size()),Fxy(F.size()),Fyy(F.size());
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        auto z=F[idx(y,x,n)];
        double kx=kx_[x], ky=ky_[y];
        std::complex<double> I(0,1);
        Fx[idx(y,x,n)]=I*kx*z;
        Fy[idx(y,x,n)]=I*ky*z;
        Fxx[idx(y,x,n)]=-kx*kx*z;
        Fxy[idx(y,x,n)]=-kx*ky*z;
        Fyy[idx(y,x,n)]=-ky*ky*z;
    }
    return {f,impl_->inverse_real(Fx),impl_->inverse_real(Fy),
            impl_->inverse_real(Fxx),impl_->inverse_real(Fxy),impl_->inverse_real(Fyy)};
}

Vec PeriodicSpectral2D::poisson_zero_mean(const Vec& rhs) const{
    auto R=impl_->forward_real(rhs);
    std::vector<std::complex<double>> P(R.size(),0.0);
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double k2=kx_[x]*kx_[x]+ky_[y]*ky_[y];
        if(k2>0) P[idx(y,x,n)] = -R[idx(y,x,n)]/k2;
    }
    return impl_->inverse_real(P);
}

std::vector<double> PeriodicSpectral2D::nodes() const{
    std::vector<double> x(n);
    for(int i=0;i<n;++i) x[i] = -Length/2.0 + Length*i/n;
    return x;
}

std::vector<double> PeriodicSpectral2D::weights2d() const{
    return std::vector<double>(n*n, (Length/n)*(Length/n));
}

const char* PeriodicSpectral2D::backend_name() const {
    return impl_->backend_name();
}
}
