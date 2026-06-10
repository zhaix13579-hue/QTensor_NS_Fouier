#include "small_linalg.hpp"

namespace be {
Mat3 zero3(){ Mat3 A{}; A.fill(0.0); return A; }
Mat3 eye3(){ Mat3 A=zero3(); for(int i=0;i<3;++i) M3(A,i,i)=1.0; return A; }
Mat5 zero5(){ Mat5 A{}; A.fill(0.0); return A; }
Mat5 eye5(){ Mat5 A=zero5(); for(int i=0;i<5;++i) M5(A,i,i)=1.0; return A; }
Mat5 add5(const Mat5& A, const Mat5& B, double a, double b){ Mat5 C; for(int i=0;i<25;++i) C[i]=a*A[i]+b*B[i]; return C; }
Mat5 scale5(const Mat5& A, double s){ Mat5 C; for(int i=0;i<25;++i) C[i]=s*A[i]; return C; }
Mat5 transpose5(const Mat5& A){ Mat5 C=zero5(); for(int i=0;i<5;++i) for(int j=0;j<5;++j) M5(C,i,j)=M5(A,j,i); return C; }
Mat5 mul5(const Mat5& A, const Mat5& B){ Mat5 C=zero5(); for(int i=0;i<5;++i) for(int k=0;k<5;++k){ double aik=M5(A,i,k); for(int j=0;j<5;++j) M5(C,i,j)+=aik*M5(B,k,j);} return C; }

Mat5 inv5(const Mat5& A){
    double aug[5][10];
    for(int i=0;i<5;++i){ for(int j=0;j<5;++j) aug[i][j]=M5(A,i,j); for(int j=0;j<5;++j) aug[i][5+j]=(i==j); }
    for(int col=0; col<5; ++col){
        int piv=col; double best=std::abs(aug[col][col]);
        for(int r=col+1;r<5;++r){ double v=std::abs(aug[r][col]); if(v>best){best=v;piv=r;} }
        if(best < 1e-14) throw std::runtime_error("singular 5x5 matrix");
        if(piv!=col) for(int j=0;j<10;++j) std::swap(aug[piv][j], aug[col][j]);
        double d=aug[col][col]; for(int j=0;j<10;++j) aug[col][j]/=d;
        for(int r=0;r<5;++r) if(r!=col){ double f=aug[r][col]; for(int j=0;j<10;++j) aug[r][j]-=f*aug[col][j]; }
    }
    Mat5 B=zero5(); for(int i=0;i<5;++i) for(int j=0;j<5;++j) M5(B,i,j)=aug[i][5+j]; return B;
}

Vec3 mat3_vec(const Mat3& A, const Vec3& x){ Vec3 y{}; for(int i=0;i<3;++i) for(int j=0;j<3;++j) y[i]+=M3(A,i,j)*x[j]; return y; }
Mat3 mat3_from_q(double q1,double q2,double q3,double q4,double q5){
    Mat3 Q=zero3();
    M3(Q,0,0)=2*q1/3.0; M3(Q,0,1)=M3(Q,1,0)=q3/2.0; M3(Q,0,2)=M3(Q,2,0)=q4/2.0;
    M3(Q,1,1)=q2-q1/3.0; M3(Q,1,2)=M3(Q,2,1)=q5/2.0; M3(Q,2,2)=-q2-q1/3.0;
    return Q;
}
double det3(const Mat3& A){
    return M3(A,0,0)*(M3(A,1,1)*M3(A,2,2)-M3(A,1,2)*M3(A,2,1))
         - M3(A,0,1)*(M3(A,1,0)*M3(A,2,2)-M3(A,1,2)*M3(A,2,0))
         + M3(A,0,2)*(M3(A,1,0)*M3(A,2,1)-M3(A,1,1)*M3(A,2,0));
}
Mat3 inv3(const Mat3& A){
    double d=det3(A); if(std::abs(d)<1e-15) throw std::runtime_error("singular 3x3");
    Mat3 B=zero3();
    M3(B,0,0)=(M3(A,1,1)*M3(A,2,2)-M3(A,1,2)*M3(A,2,1))/d;
    M3(B,0,1)=-(M3(A,0,1)*M3(A,2,2)-M3(A,0,2)*M3(A,2,1))/d;
    M3(B,0,2)=(M3(A,0,1)*M3(A,1,2)-M3(A,0,2)*M3(A,1,1))/d;
    M3(B,1,0)=-(M3(A,1,0)*M3(A,2,2)-M3(A,1,2)*M3(A,2,0))/d;
    M3(B,1,1)=(M3(A,0,0)*M3(A,2,2)-M3(A,0,2)*M3(A,2,0))/d;
    M3(B,1,2)=-(M3(A,0,0)*M3(A,1,2)-M3(A,0,2)*M3(A,1,0))/d;
    M3(B,2,0)=(M3(A,1,0)*M3(A,2,1)-M3(A,1,1)*M3(A,2,0))/d;
    M3(B,2,1)=-(M3(A,0,0)*M3(A,2,1)-M3(A,0,1)*M3(A,2,0))/d;
    M3(B,2,2)=(M3(A,0,0)*M3(A,1,1)-M3(A,0,1)*M3(A,1,0))/d;
    return B;
}

Eig3 symmetric_eigen3(const Mat3& Ain){
    Mat3 A=Ain, V=eye3();
    for(int sweep=0;sweep<50;++sweep){
        int p=0,q=1; double maxoff=std::abs(M3(A,0,1));
        if(std::abs(M3(A,0,2))>maxoff){p=0;q=2;maxoff=std::abs(M3(A,0,2));}
        if(std::abs(M3(A,1,2))>maxoff){p=1;q=2;maxoff=std::abs(M3(A,1,2));}
        if(maxoff<1e-14) break;
        double app=M3(A,p,p), aqq=M3(A,q,q), apq=M3(A,p,q);
        double tau=(aqq-app)/(2*apq);
        double t=(tau>=0?1.0:-1.0)/(std::abs(tau)+std::sqrt(1+tau*tau));
        double c=1/std::sqrt(1+t*t), s=t*c;
        for(int k=0;k<3;++k){ double aik=M3(A,k,p), akq=M3(A,k,q); M3(A,k,p)=c*aik-s*akq; M3(A,k,q)=s*aik+c*akq; }
        for(int k=0;k<3;++k){ double aip=M3(A,p,k), aiq=M3(A,q,k); M3(A,p,k)=c*aip-s*aiq; M3(A,q,k)=s*aip+c*aiq; }
        M3(A,p,q)=M3(A,q,p)=0.0;
        for(int k=0;k<3;++k){ double vip=M3(V,k,p), viq=M3(V,k,q); M3(V,k,p)=c*vip-s*viq; M3(V,k,q)=s*vip+c*viq; }
    }
    std::array<int,3> idx{0,1,2};
    std::sort(idx.begin(), idx.end(), [&](int a,int b){return M3(A,a,a)>M3(A,b,b);});
    Eig3 e; e.vectors=zero3();
    for(int c=0;c<3;++c){ e.values[c]=M3(A,idx[c],idx[c]); for(int r=0;r<3;++r) M3(e.vectors,r,c)=M3(V,r,idx[c]); }
    return e;
}

std::array<double,4> solve4x4(std::array<double,16> A, std::array<double,4> b){
    double aug[4][5];
    for(int i=0;i<4;++i){ for(int j=0;j<4;++j) aug[i][j]=A[4*i+j]; aug[i][4]=b[i]; }
    for(int col=0;col<4;++col){
        int piv=col; double best=std::abs(aug[col][col]);
        for(int r=col+1;r<4;++r){ if(std::abs(aug[r][col])>best){best=std::abs(aug[r][col]);piv=r;} }
        if(best<1e-15) throw std::runtime_error("singular 4x4 interpolation system");
        if(piv!=col) for(int j=0;j<5;++j) std::swap(aug[piv][j], aug[col][j]);
        double d=aug[col][col]; for(int j=col;j<5;++j) aug[col][j]/=d;
        for(int r=0;r<4;++r) if(r!=col){ double f=aug[r][col]; for(int j=col;j<5;++j) aug[r][j]-=f*aug[col][j]; }
    }
    return {aug[0][4],aug[1][4],aug[2][4],aug[3][4]};
}

} // namespace be
