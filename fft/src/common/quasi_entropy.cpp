#include "quasi_entropy.hpp"
#include <cmath>
#include <stdexcept>

namespace be {

static void closure_basis(Mat5& X1,Mat5& X2,Mat5& X3,Mat5& X4,Mat5& X5,Mat5& X6){
    X1=zero5(); X2=zero5(); X3=zero5(); X4=zero5(); X5=zero5(); X6=zero5();
    const double d1[5]={-9,-3,-12,-12,-12}; for(int i=0;i<5;++i) M5(X1,i,i)=d1[i];
    const double d2[5]={-1.5,0.5,-1,-1,2}; for(int i=0;i<5;++i) M5(X2,i,i)=d2[i];
    M5(X3,0,1)=M5(X3,1,0)=1.5; M5(X3,2,2)=-3; M5(X3,3,3)=3; M5(X3,4,4)=0;
    const double d4[5]={18.0/35.0,1.0/35.0,-16.0/35.0,-16.0/35.0,4.0/35.0}; for(int i=0;i<5;++i) M5(X4,i,i)=d4[i];
    M5(X5,0,0)=27.0/140.0; M5(X5,0,1)=M5(X5,1,0)=-3.0/28.0; M5(X5,1,1)=19.0/140.0; M5(X5,2,2)=-16.0/35.0; M5(X5,3,3)=4.0/35.0; M5(X5,4,4)=-16.0/35.0;
    M5(X6,0,0)=-9.0/35.0; M5(X6,0,1)=M5(X6,1,0)=3.0/28.0; M5(X6,1,1)=-1.0/70.0; M5(X6,2,2)=18.0/35.0; M5(X6,3,3)=-2.0/35.0; M5(X6,4,4)=-2.0/35.0;
}

QE4Result quasi_entropy4(const Vec3& a, double s, double b){
    Mat5 X1,X2,X3,X4,X5,X6; closure_basis(X1,X2,X3,X4,X5,X6);
    Mat5 PR = add5(add5(scale5(X4,a[0]), scale5(X5,a[1])), scale5(X6,a[2]));
    Mat5 sx2bx3 = add5(scale5(X2,s), scale5(X3,b));
    Mat5 R1 = add5(add5(scale5(X1,-1.0/45.0), scale5(sx2bx3,-4.0/21.0)), PR);
    Mat5 R3 = add5(add5(scale5(X1,-1.0/15.0), scale5(sx2bx3,4.0/7.0)), scale5(PR,0.5));
    Mat5 R4 = add5(add5(scale5(X1,-1.0/60.0), scale5(sx2bx3,-1.0/14.0)), scale5(PR,-0.5));

    double W1[3] = {(2*s+1)/3.0, (1-s+3*b)/3.0, (1-s-3*b)/3.0};
    double W2[3] = {(1-s)/3.0, (2+s-3*b)/6.0, (2+s+3*b)/6.0};
    double T[3] = {-b, 0.5*(s+b), 0.5*(b-s)};
    double Block_R22 = M5(R1,1,1)-b*b;
    double Block_R12 = M5(R1,0,1)-s*b;
    double Block_1 = M5(R1,0,0)-s*s;
    double Block_2 = Block_1*Block_R22 - Block_R12*Block_R12;
    double Block_3 = M5(R3,0,0)*M5(R3,1,1)-M5(R3,0,1)*M5(R3,0,1);
    double Block_4 = W2[0]*M5(R4,4,4)-T[0]*T[0];
    double Block_5 = W2[2]*M5(R4,2,2)-T[2]*T[2];
    double Block_6 = M5(R4,0,0)*M5(R4,1,1)-M5(R4,0,1)*M5(R4,0,1);
    double Block_7 = W2[1]*M5(R4,3,3)-T[1]*T[1];
    double tests[] = {Block_1,Block_2,M5(R1,2,2),M5(R1,3,3),M5(R1,4,4),M5(R3,0,0),Block_3,M5(R3,2,2),M5(R3,3,3),M5(R3,4,4),W1[0],W1[1],W1[2],W2[0],Block_4,W2[2],Block_5,W2[1],Block_6,Block_7};
    for(double x: tests){ if(!(x>0.0) || !std::isfinite(x)) return {0.0,{0,0,0},false}; }
    double DP_1=1.0/Block_2, DP_2=1.0/Block_3, DP_3=1.0/Block_6;
    double DP_4=1.0/M5(R1,2,2)+1.0/M5(R3,2,2);
    double DP_5=1.0/M5(R1,3,3)+1.0/M5(R3,3,3);
    double DP_6=1.0/M5(R1,4,4)+1.0/M5(R3,4,4);
    double DP_7=W2[0]/Block_4, DP_8=W2[1]/Block_7, DP_9=W2[2]/Block_5;
    QE4Result r; r.positive=true;
    r.value = -std::log(Block_2)-2*std::log(Block_3)-2*std::log(Block_6)
      -(std::log(M5(R1,2,2))+std::log(M5(R1,3,3))+std::log(M5(R1,4,4))+2*(std::log(M5(R3,2,2))+std::log(M5(R3,3,3))+std::log(M5(R3,4,4))))
      -2*std::log(Block_4)-2*std::log(Block_7)-2*std::log(Block_5)
      -std::log(W1[0])-std::log(W1[1])-std::log(W1[2])+10*std::log(6.0)+std::log(1024.0);
    r.grad[0] = -DP_1*(18.0/35.0*Block_R22+1.0/35.0*Block_1)
      -2*DP_2*(1.0/70.0*M5(R3,0,0)+9.0/35.0*M5(R3,1,1)) + 2*DP_3*(1.0/70.0*M5(R4,0,0)+9.0/35.0*M5(R4,1,1))
      +16.0/35.0*(DP_4+DP_5)-4.0/35.0*DP_6 +4.0/35.0*DP_7-16.0/35.0*DP_8-16.0/35.0*DP_9;
    r.grad[1] = -DP_1*(27.0/140.0*Block_R22+19.0/140.0*Block_1+3.0/14.0*Block_R12)
      -2*DP_2*(19.0/280.0*M5(R3,0,0)+27.0/280.0*M5(R3,1,1)+3.0/28.0*M5(R3,0,1)) + 2*DP_3*(19.0/280.0*M5(R4,0,0)+27.0/280.0*M5(R4,1,1)+3.0/28.0*M5(R4,0,1))
      +16.0/35.0*(DP_4+DP_6)-4.0/35.0*DP_5 -16.0/35.0*DP_7+4.0/35.0*DP_8-16.0/35.0*DP_9;
    r.grad[2] = DP_1*(9.0/35.0*Block_R22+1.0/70.0*Block_1+3.0/14.0*Block_R12)
      +2*DP_2*(1.0/140.0*M5(R3,0,0)+9.0/70.0*M5(R3,1,1)+3.0/28.0*M5(R3,0,1)) -2*DP_3*(1.0/140.0*M5(R4,0,0)+9.0/70.0*M5(R4,1,1)+3.0/28.0*M5(R4,0,1))
      +2.0/35.0*(DP_5+DP_6)-18.0/35.0*DP_4 -2.0/35.0*DP_7-2.0/35.0*DP_8+18.0/35.0*DP_9;
    return r;
}

static inline double det_sym3(double a11,double a12,double a13,double a22,double a23,double a33){
    return a11*a22*a33 + 2*a12*a13*a23 - a11*a23*a23 - a22*a13*a13 - a33*a12*a12;
}

double quasi_entropy2_point(double q1,double q2,double q3,double q4,double q5){
    double A11=2*q1/3.0+1.0/3.0, A12=q3/2.0, A13=q4/2.0, A22=-q1/3.0+q2+1.0/3.0, A23=q5/2.0, A33=-q1/3.0-q2+1.0/3.0;
    double B11=1.0/3.0-q1/3.0, B12=-q3/4.0, B13=-q4/4.0, B22=1.0/3.0+q1/6.0-q2/2.0, B23=-q5/4.0, B33=1.0/3.0+q1/6.0+q2/2.0;
    double da=det_sym3(A11,A12,A13,A22,A23,A33), db=det_sym3(B11,B12,B13,B22,B23,B33);
    if(!(da>0 && db>0)) return std::numeric_limits<double>::infinity();
    return -std::log(da)-2*std::log(db);
}

std::array<double,5> quasi_entropy2_grad_point(double q1,double q2,double q3,double q4,double q5){
    double Q1_11=1.0/3.0+2.0/3.0*q1, Q1_22=1.0/3.0-1.0/3.0*q1+q2, Q1_33=1.0/3.0-1.0/3.0*q1-q2;
    double Q2_11=1.0/3.0-1.0/3.0*q1, Q2_22=1.0/3.0+1.0/6.0*q1-0.5*q2, Q2_33=1.0/3.0+1.0/6.0*q1+0.5*q2;
    double det1 = Q1_11*Q1_22*Q1_33 +0.25*q3*q4*q5 -0.25*q4*q4*Q1_22 -0.25*q3*q3*Q1_33 -0.25*q5*q5*Q1_11;
    double det2 = Q2_11*Q2_22*Q2_33 -1.0/32.0*q3*q4*q5 -1.0/16.0*q4*q4*Q2_22 -1.0/16.0*q3*q3*Q2_33 -1.0/16.0*q5*q5*Q2_11;
    double id1=1.0/det1, id2=1.0/det2;
    std::array<double,5> g;
    double xl1=(2.0/3.0*Q1_22*Q1_33 -1.0/3.0*Q1_11*Q1_33 -1.0/3.0*Q1_11*Q1_22 +1.0/12.0*q4*q4 +1.0/12.0*q3*q3 -1.0/6.0*q5*q5)*id1;
    double xr1=(-1.0/3.0*Q2_22*Q2_33 +1.0/6.0*Q2_11*Q2_22 +1.0/6.0*Q2_11*Q2_33 +1.0/48.0*q5*q5 -1.0/96.0*q4*q4 -1.0/96.0*q3*q3)*id2;
    g[0]=-xl1-2*xr1;
    double xl2=(Q1_11*Q1_33-Q1_11*Q1_22-0.25*q4*q4+0.25*q3*q3)*id1;
    double xr2=(-0.5*Q2_11*Q2_33+0.5*Q2_11*Q2_22+1.0/32.0*q4*q4-1.0/32.0*q3*q3)*id2;
    g[1]=-xl2-2*xr2;
    double xl3=(0.25*q4*q5-0.5*q3*Q1_33)*id1;
    double xr3=(-1.0/32.0*q4*q5-0.125*q3*Q2_33)*id2;
    g[2]=-xl3-2*xr3;
    double xl4=(0.25*q3*q5-0.5*q4*Q1_22)*id1;
    double xr4=(-1.0/32.0*q3*q5-0.125*q4*Q2_22)*id2;
    g[3]=-xl4-2*xr4;
    double xl5=(0.25*q3*q4-0.5*q5*Q1_11)*id1;
    double xr5=(-1.0/32.0*q3*q4-0.125*q5*Q2_11)*id2;
    g[4]=-xl5-2*xr5;
    return g;
}

bool quasi_entropy2_admissible_state(const Vec& q, int n){
    const int N=n*n; const bool inter8=(int)q.size()==8*N; const int stride=inter8?8:5;
    const double tol=100*std::numeric_limits<double>::epsilon();
    for(int k=0;k<N;++k){
        double q1=q[stride*k], q2=q[stride*k+1], q3=q[stride*k+2], q4=q[stride*k+3], q5=q[stride*k+4];
        double A11=2.0/3*q1+1.0/3, A12=0.5*q3, A13=0.5*q4, A22=-q1/3+q2+1.0/3, A23=0.5*q5, A33=-q1/3-q2+1.0/3;
        double B11=1.0/3-q1/3, B12=-0.25*q3, B13=-0.25*q4, B22=1.0/3+q1/6-0.5*q2, B23=-0.25*q5, B33=1.0/3+q1/6+0.5*q2;
        double Am=A11*A22-A12*A12, Ad=det_sym3(A11,A12,A13,A22,A23,A33);
        double Bm=B11*B22-B12*B12, Bd=det_sym3(B11,B12,B13,B22,B23,B33);
        if(!(A11>tol && Am>tol && Ad>tol && B11>tol && Bm>tol && Bd>tol)) return false;
    }
    return true;
}

Vec quasi_entropy2_grad(const Vec& q, int n, bool interleaved8){
    int N=n*n, stride=interleaved8?8:5; Vec g(5*N);
    for(int k=0;k<N;++k){ auto gg=quasi_entropy2_grad_point(q[stride*k],q[stride*k+1],q[stride*k+2],q[stride*k+3],q[stride*k+4]); for(int a=0;a<5;++a) g[5*k+a]=gg[a]; }
    return g;
}

Vec3 q_eigenvalues_from_coeffs(double q1,double q2,double q3,double q4,double q5){ return symmetric_eigen3(mat3_from_q(q1,q2,q3,q4,q5)).values; }

} // namespace be
