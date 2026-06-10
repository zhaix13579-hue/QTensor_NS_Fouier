#include "closure.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace be {
void closure_basis_matrices(Mat5& X1,Mat5& X2,Mat5& X3,Mat5& X4,Mat5& X5,Mat5& X6){
    X1=zero5(); X2=zero5(); X3=zero5(); X4=zero5(); X5=zero5(); X6=zero5();
    const double d1[5]={-9,-3,-12,-12,-12}; for(int i=0;i<5;++i) M5(X1,i,i)=d1[i];
    const double d2[5]={-1.5,0.5,-1,-1,2}; for(int i=0;i<5;++i) M5(X2,i,i)=d2[i];
    M5(X3,0,1)=M5(X3,1,0)=1.5; M5(X3,2,2)=-3; M5(X3,3,3)=3;
    const double d4[5]={18.0/35.0,1.0/35.0,-16.0/35.0,-16.0/35.0,4.0/35.0}; for(int i=0;i<5;++i) M5(X4,i,i)=d4[i];
    M5(X5,0,0)=27.0/140.0; M5(X5,0,1)=M5(X5,1,0)=-3.0/28.0; M5(X5,1,1)=19.0/140.0; M5(X5,2,2)=-16.0/35.0; M5(X5,3,3)=4.0/35.0; M5(X5,4,4)=-16.0/35.0;
    M5(X6,0,0)=-9.0/35.0; M5(X6,0,1)=M5(X6,1,0)=3.0/28.0; M5(X6,1,1)=-1.0/70.0; M5(X6,2,2)=18.0/35.0; M5(X6,3,3)=-2.0/35.0; M5(X6,4,4)=-2.0/35.0;
}
Mat5 block5_apply_single(const Mat5& A, const Mat5& B){ return mul5(A,B); }
void block5_matvec(const Block5Field& A, const Vec& x5, Vec& y5){
    if((int)x5.size()!=5*A.N) throw std::runtime_error("block5_matvec length mismatch");
    y5.assign(x5.size(),0.0);
    #pragma omp parallel for if(A.N>256)
    for(int k=0;k<A.N;++k){
        for(int r=0;r<5;++r){ double s=0; for(int c=0;c<5;++c) s+=M5(A.block[k],r,c)*x5[5*k+c]; y5[5*k+r]=s; }
    }
}
std::vector<Vec3> default_a_storage(int n){ return std::vector<Vec3>(n*n, Vec3{0,0,0}); }

static Mat5 make_V(const Mat3& eigvec){
    Vec3 n1{M3(eigvec,0,0),M3(eigvec,1,0),M3(eigvec,2,0)};
    Vec3 n2{M3(eigvec,0,1),M3(eigvec,1,1),M3(eigvec,2,1)};
    Vec3 n3{M3(eigvec,0,2),M3(eigvec,1,2),M3(eigvec,2,2)};
    Mat5 V=zero5();
    auto n=[&](const Vec3& v,int i){return v[i];};
    M5(V,0,0)=n(n1,0)*n(n1,0)-1.0/3; M5(V,0,1)=n(n1,1)*n(n1,1)-n(n1,2)*n(n1,2); M5(V,0,2)=n(n1,0)*n(n1,1); M5(V,0,3)=n(n1,0)*n(n1,2); M5(V,0,4)=n(n1,1)*n(n1,2);
    M5(V,1,0)=n(n2,0)*n(n2,0)-n(n3,0)*n(n3,0); M5(V,1,1)=n(n2,1)*n(n2,1)-n(n2,2)*n(n2,2)-n(n3,1)*n(n3,1)+n(n3,2)*n(n3,2); M5(V,1,2)=n(n2,0)*n(n2,1)-n(n3,0)*n(n3,1); M5(V,1,3)=n(n2,0)*n(n2,2)-n(n3,0)*n(n3,2); M5(V,1,4)=n(n2,1)*n(n2,2)-n(n3,1)*n(n3,2);
    M5(V,2,0)=n(n1,0)*n(n2,0); M5(V,2,1)=n(n1,1)*n(n2,1)-n(n1,2)*n(n2,2); M5(V,2,2)=0.5*(n(n1,0)*n(n2,1)+n(n1,1)*n(n2,0)); M5(V,2,3)=0.5*(n(n1,0)*n(n2,2)+n(n1,2)*n(n2,0)); M5(V,2,4)=0.5*(n(n1,1)*n(n2,2)+n(n1,2)*n(n2,1));
    M5(V,3,0)=n(n1,0)*n(n3,0); M5(V,3,1)=n(n1,1)*n(n3,1)-n(n1,2)*n(n3,2); M5(V,3,2)=0.5*(n(n1,0)*n(n3,1)+n(n1,1)*n(n3,0)); M5(V,3,3)=0.5*(n(n1,0)*n(n3,2)+n(n1,2)*n(n3,0)); M5(V,3,4)=0.5*(n(n1,1)*n(n3,2)+n(n1,2)*n(n3,1));
    M5(V,4,0)=n(n2,0)*n(n3,0); M5(V,4,1)=n(n2,1)*n(n3,1)-n(n2,2)*n(n3,2); M5(V,4,2)=0.5*(n(n2,0)*n(n3,1)+n(n2,1)*n(n3,0)); M5(V,4,3)=0.5*(n(n2,0)*n(n3,2)+n(n2,2)*n(n3,0)); M5(V,4,4)=0.5*(n(n2,1)*n(n3,2)+n(n2,2)*n(n3,1));
    for(int r=0;r<5;++r){ M5(V,r,0)*=1.5; M5(V,r,1)*=0.5; M5(V,r,2)*=2; M5(V,r,3)*=2; M5(V,r,4)*=2; }
    return V;
}

ClosureData build_closure_from_state(const Vec& qv, int n, const std::vector<Vec3>& a_prev, int iter_time){
    int N=n*n; if((int)qv.size()!=8*N) throw std::runtime_error("state length mismatch for closure");
    ClosureData C; C.M.n=C.Minv.n=C.m4P.n=C.Q4.n=n; C.M.N=C.Minv.N=C.m4P.N=C.Q4.N=N;
    C.M.block.resize(N); C.Minv.block.resize(N); C.m4P.block.resize(N); C.Q4.block.resize(N); C.a.resize(N); C.M_eigs.resize(5*N); C.Minv_eigs.resize(5*N);
    Mat5 X1,X2,X3,X4,X5,X6; closure_basis_matrices(X1,X2,X3,X4,X5,X6);
    long long bfgs_iter_total = 0;
    int bfgs_iter_max = 0;
    int bfgs_converged_count = 0;
    #pragma omp parallel for reduction(+:bfgs_iter_total,bfgs_converged_count) reduction(max:bfgs_iter_max) if(N>128)
    for(int k=0;k<N;++k){
        double q1=qv[8*k],q2=qv[8*k+1],q3=qv[8*k+2],q4=qv[8*k+3],q5=qv[8*k+4];
        auto eig=symmetric_eigen3(mat3_from_q(q1,q2,q3,q4,q5));
        double l1=eig.values[0], l2=eig.values[1], l3=eig.values[2];
        if(!(l1>-1.0/3 && l1<2.0/3 && l2>-1.0/3 && l2<2.0/3 && l3>-1.0/3 && l3<2.0/3)) throw std::runtime_error("Q eigenvalue outside physical simplex");
        double s=1.5*l1, b=0.5*(l2-l3);
        Vec3 a0{};
        bool use_prev=false;
        if(iter_time!=1 && k<(int)a_prev.size()) use_prev=quasi_entropy4(a_prev[k],s,b).positive;
        if(use_prev) a0=a_prev[k]; else {
            double th1=1.0/3+l1, th2=1.0/3+l2, th3=1.0/3+l3; double mt=std::min({th1,th2,th3});
            a0={th1+th3-mt, th2+th3-mt, 2*th3-mt};
        }
        auto br=bfgs_quasi_entropy4(a0,s,b,100,1e-6);
        bfgs_iter_total += br.iter;
        bfgs_iter_max = std::max(bfgs_iter_max, br.iter);
        if(br.converged) ++bfgs_converged_count;
        Vec3 a=br.a; C.a[k]=a;
        Mat5 V=make_V(eig.vectors), VT=transpose5(V);
        Mat5 P=add5(add5(scale5(X4,a[0]), scale5(X5,a[1])), scale5(X6,a[2]));
        Mat5 Q4=mul5(mul5(VT,P),V);
        C.Q4.block[k]=Q4;
        C.m4P.block[k]=add5(scale5(X1,1.0/15.0), scale5(Q4,2.0));
        Mat5 sx2bx3=add5(scale5(X2,s), scale5(X3,b));
        Mat5 core=add5(scale5(X1,-2.0/15.0), scale5(sx2bx3,-4.0/7.0));
        Mat5 M=add5(mul5(mul5(VT,core),V), scale5(Q4,-4.0));
        C.M.block[k]=M; C.Minv.block[k]=inv5(M);
        // Fast diagnostics: store diagonal entries, not exact eigs. This avoids calling an extra dense eigensolver for 5x5.
        for(int i=0;i<5;++i){ C.M_eigs[5*k+i]=M5(M,i,i); C.Minv_eigs[5*k+i]=M5(C.Minv.block[k],i,i); }
    }
    C.bfgs_iter_total = bfgs_iter_total;
    C.bfgs_iter_max = bfgs_iter_max;
    C.bfgs_converged_count = bfgs_converged_count;
    return C;
}
} // namespace be
