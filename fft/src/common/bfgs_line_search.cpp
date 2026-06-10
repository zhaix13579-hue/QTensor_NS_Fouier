#include "bfgs_line_search.hpp"
#include <cmath>
#include <iostream>
#include <limits>

namespace be {
static bool wolfe(double a,double rho,double sigma,double phia,double phi0,double difa,double dif0,double a0){
    return phia-phi0 <= rho*(a-a0)*dif0 && difa >= sigma*dif0;
}
static double safe_cubic_min(double A,double B,double C){
    double disc=B*B-3*A*C;
    if(std::abs(A)<1e-15 || disc<0 || !std::isfinite(disc)) return std::numeric_limits<double>::quiet_NaN();
    return (-B+std::sqrt(disc))/(3*A);
}
static double min_interp_three(double a0,double a1,double a2,double p0,double p1,double p2,double d0,double d1,int tab){
    std::array<double,16> A; std::array<double,4> rhs;
    auto row=[&](int r,double x){ A[4*r+0]=x*x*x; A[4*r+1]=x*x; A[4*r+2]=x; A[4*r+3]=1.0; };
    row(0,a0); row(1,a1); row(2,a2);
    double x=(tab==0)?a0:a1; A[12]=3*x*x; A[13]=2*x; A[14]=1.0; A[15]=0.0;
    rhs={p0,p1,p2,(tab==0)?d0:d1};
    try{ auto v=solve4x4(A,rhs); double m=safe_cubic_min(v[0],v[1],v[2]); if(std::isfinite(m)) return m; }catch(...){ }
    return 0.5*(a0+a2);
}
static double min_interp_two(double a0,double a2,double p0,double p2,double d0,double d2){
    std::array<double,16> A; std::array<double,4> rhs;
    auto row=[&](int r,double x){ A[4*r+0]=x*x*x; A[4*r+1]=x*x; A[4*r+2]=x; A[4*r+3]=1.0; };
    row(0,a0); row(1,a2); A[8]=3*a0*a0; A[9]=2*a0; A[10]=1; A[11]=0; A[12]=3*a2*a2; A[13]=2*a2; A[14]=1; A[15]=0;
    rhs={p0,p2,d0,d2};
    try{ auto v=solve4x4(A,rhs); double m=safe_cubic_min(v[0],v[1],v[2]); if(std::isfinite(m)) return m; }catch(...){ }
    return 0.5*(a0+a2);
}

double line_search_wolfe(const ScalarFun& phi, const ScalarFun& dif, const MarkFun& mark){
    const double rho=0.05, sigma=0.9;
    double a0=0.0, a2=2.0;
    while(!mark(a2)){
        if(a2<1e-6) return 0.5*(a0+a2);
        a2*=0.5;
    }
    double a1=0.5*(a0+a2), a=a1;
    double phi0=phi(a0), phi1=phi(a1), phi2=phi(a2);
    double dif0=dif(a0), dif1=dif(a1), dif2=dif(a2);
    if(wolfe(a1,rho,sigma,phi1,phi0,dif1,dif0,a0)) return a1;
    int Flag=1;
    if(a0<a1 && a1<a2 && phi0>phi1 && phi2>phi1) Flag=1;
    else if(a0<a2 && phi0<phi2 && dif0<0) Flag=2;
    else if(a0<a2 && phi0>phi2 && dif0<0 && dif2>0) Flag=3;
    else if(a0<a2 && phi0>phi2 && dif0<0 && dif2<0) Flag=4;
    for(int num=0; num<100 && std::abs(dif(a))>1e-12; ++num){
        if(Flag==0) break;
        if(Flag==1){
            double eps=1e-3; a=min_interp_three(a0,a1,a2,phi0,phi1,phi2,dif0,dif1,0);
            if(std::abs(a-a1)<eps) a=min_interp_three(a0,a1,a2,phi0,phi1,phi2,dif0,dif1,1);
            if(!(a>std::min(a0,a2) && a<std::max(a0,a2))) a=0.5*(a0+a2);
            double phia=phi(a), difa=dif(a);
            if(wolfe(a,rho,sigma,phia,phi0,difa,dif0,a0)) Flag=0;
            else if(a<a1){ if(phia>phi1){a0=a;phi0=phia;dif0=difa;} else {a2=a1;phi2=phi1;dif2=dif1;a1=a;phi1=phia;dif1=difa;} }
            else { if(phia>phi1){a2=a;phi2=phia;dif2=difa;} else {a0=a1;phi0=phi1;dif0=dif1;a1=a;phi1=phia;dif1=difa;} }
        } else if(Flag==2){
            a1=min_interp_two(a0,a2,phi0,phi2,dif0,dif2); double phi1n=phi(a1), dif1n=dif(a1);
            if(wolfe(a1,rho,sigma,phi1n,phi0,dif1n,dif0,a0)) Flag=0; else if(phi1n<phi0 && phi1n<phi2) Flag=1;
            phi1=phi1n; dif1=dif1n; a=a1;
        } else if(Flag==3){
            a1=min_interp_two(a0,a2,phi0,phi2,dif0,dif2); double phi1n=phi(a1), dif1n=dif(a1);
            if(wolfe(a1,rho,sigma,phi1n,phi0,dif1n,dif0,a0)) Flag=0;
            else if(phi1n<phi0 && phi1n<phi2) Flag=1;
            else { if(dif1n>0){Flag=3; a2=a1; phi2=phi1n; dif2=dif1n;} else {Flag=2; a0=a1; phi0=phi1n; dif0=dif1n;} }
            phi1=phi1n; dif1=dif1n; a=a1;
        } else if(Flag==4){
            a1=a2; phi1=phi2; dif1=dif2; double amax=-1;
            if(amax==-1) a2*=2.0;
            while(!mark(a2)){ amax=a2; a2=0.5*(a1+amax); }
            phi2=phi(a2); dif2=dif(a2); a=a2;
            if(wolfe(a2,rho,sigma,phi2,phi0,dif2,dif0,a0)) Flag=0;
            else if(phi1<phi2 && phi1<phi0) Flag=1; else if(dif2>0) Flag=2; else Flag=4;
        }
    }
    return a;
}

BFGSResult bfgs_quasi_entropy4(const Vec3& a0, double s, double b, int max_iter, double tol){
    Mat3 H=eye3(); Vec3 a=a0; QE4Result q=quasi_entropy4(a,s,b);
    if(!q.positive) throw std::runtime_error("BFGS initial a0 is outside quasi_entropy4 domain");
    Vec3 grad=q.grad; int k=0;
    auto nrm=[&](const Vec3& x){ return std::sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]); };
    while(nrm(grad)>tol && k<max_iter){
        Vec3 dir{}; for(int i=0;i<3;++i) for(int j=0;j<3;++j) dir[i]-=M3(H,i,j)*grad[j];
        auto phi=[&](double alpha){ Vec3 aa{a[0]+alpha*dir[0],a[1]+alpha*dir[1],a[2]+alpha*dir[2]}; return quasi_entropy4(aa,s,b).value; };
        auto dif=[&](double alpha){ Vec3 aa{a[0]+alpha*dir[0],a[1]+alpha*dir[1],a[2]+alpha*dir[2]}; auto r=quasi_entropy4(aa,s,b); return r.grad[0]*dir[0]+r.grad[1]*dir[1]+r.grad[2]*dir[2]; };
        auto mark=[&](double alpha){ Vec3 aa{a[0]+alpha*dir[0],a[1]+alpha*dir[1],a[2]+alpha*dir[2]}; return quasi_entropy4(aa,s,b).positive; };
        double alpha=line_search_wolfe(phi,dif,mark);
        Vec3 sdir{alpha*dir[0],alpha*dir[1],alpha*dir[2]}; for(int i=0;i<3;++i) a[i]+=sdir[i];
        Vec3 grad_new=quasi_entropy4(a,s,b).grad; Vec3 y{grad_new[0]-grad[0],grad_new[1]-grad[1],grad_new[2]-grad[2]};
        double ys=y[0]*sdir[0]+y[1]*sdir[1]+y[2]*sdir[2];
        if(nrm(y)<1e-10 || ys<=1e-10){ H=eye3(); }
        else {
            Vec3 Hy=mat3_vec(H,y); double yHy=y[0]*Hy[0]+y[1]*Hy[1]+y[2]*Hy[2];
            Mat3 Hn=H;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j){
                M3(Hn,i,j) += (1.0+yHy/ys)*sdir[i]*sdir[j]/ys - (sdir[i]*Hy[j]+Hy[i]*sdir[j])/ys;
            }
            for(int i=0;i<3;++i) for(int j=i+1;j<3;++j){ double sym=0.5*(M3(Hn,i,j)+M3(Hn,j,i)); M3(Hn,i,j)=M3(Hn,j,i)=sym; }
            H=Hn;
        }
        grad=grad_new; ++k;
    }
    return {a,k,nrm(grad)<=tol};
}

} // namespace be
