#include "gmres.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>

namespace be {
GMRESResult gmres(const MatVec& A, const Vec& b, const GMRESOptions& opt, const Precond& P){
    const int n=b.size(); Vec x(n,0.0); Vec r=P?P(b):b; double beta=norm2(r);
    if(beta==0.0) return {x,0,true,0.0};
    const double normb=beta;
    if(beta/normb<=opt.tol) return {x,0,true,beta/normb};
    int m = opt.restart>0 ? std::min(opt.restart, opt.max_iter) : std::min(opt.max_iter,n);
    if(m <= 0) return {x,0,false,1.0};
    int total=0; double rel=beta/normb;
    while(total<opt.max_iter){
        std::vector<Vec> V(m+1,Vec(n,0.0)); std::vector<std::vector<double>> H(m+1,std::vector<double>(m,0.0));
        for(int i=0;i<n;++i) V[0][i]=r[i]/beta;
        std::vector<double> cs(m,0.0), sn(m,0.0), g(m+1,0.0); g[0]=beta;
        int jstop=0;
        for(int j=0;j<m && total<opt.max_iter;++j,++total){
            Vec w=A(V[j]); if(P) w=P(w);
            for(int i=0;i<=j;++i){ H[i][j]=dot(w,V[i]); axpy(w,-H[i][j],V[i]); }
            H[j+1][j]=norm2(w); if(H[j+1][j]>0) for(int i=0;i<n;++i) V[j+1][i]=w[i]/H[j+1][j];
            for(int i=0;i<j;++i){ double tmp=cs[i]*H[i][j]+sn[i]*H[i+1][j]; H[i+1][j]=-sn[i]*H[i][j]+cs[i]*H[i+1][j]; H[i][j]=tmp; }
            double den=std::hypot(H[j][j],H[j+1][j]);
            if(den == 0.0) {
                cs[j]=1.0;
                sn[j]=0.0;
            } else {
                cs[j]=H[j][j]/den;
                sn[j]=H[j+1][j]/den;
            }
            H[j][j]=cs[j]*H[j][j]+sn[j]*H[j+1][j]; H[j+1][j]=0.0;
            double gj=g[j]; g[j]=cs[j]*gj; g[j+1]=-sn[j]*gj;
            rel=std::abs(g[j+1])/normb; jstop=j;
            if(rel<=opt.tol){ ++total; break; }
        }
        int k=jstop+1; std::vector<double> y(k,0.0);
        for(int i=k-1;i>=0;--i){
            double s=g[i];
            for(int jj=i+1;jj<k;++jj) s-=H[i][jj]*y[jj];
            if(std::abs(H[i][i]) <= 1.0e-30) return {x,total,false,rel};
            y[i]=s/H[i][i];
        }
        for(int jj=0;jj<k;++jj) axpy(x,y[jj],V[jj]);
        Vec Ax=A(x); Vec rr=add(b,Ax,1.0,-1.0); r=P?P(rr):rr; beta=norm2(r); rel=beta/normb;
        if(opt.verbose) std::cerr << "GMRES iter "<<total<<" rel="<<rel<<"\n";
        if(rel<=opt.tol) return {x,total,true,rel};
    }
    return {x,total,false,rel};
}
}
