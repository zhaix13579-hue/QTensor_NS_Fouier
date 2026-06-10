#include "closure.hpp"
#include <iostream>
using namespace be;
int main(){
    Vec qv(8,0.0); double s=0.45, theta=0.3; double n1=std::cos(theta), n2=std::sin(theta); double Q11=s*(n1*n1-1.0/3), Q12=s*n1*n2, Q22=s*(n2*n2-1.0/3);
    qv[0]=1.5*Q11; qv[1]=Q22+qv[0]/3.0; qv[2]=2*Q12;
    auto C=build_closure_from_state(qv,1,default_a_storage(1),1);
    std::cout << "a = "<<C.a[0][0]<<" "<<C.a[0][1]<<" "<<C.a[0][2]<<"\n";
    std::cout << "M(1,1) = "<<M5(C.M.block[0],0,0)<<"\n";
    return 0;
}
