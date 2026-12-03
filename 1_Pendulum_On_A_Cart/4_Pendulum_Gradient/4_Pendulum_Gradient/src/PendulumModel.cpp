#include "PendulumModel.hpp"
#include <cmath>
PendulumModel::PendulumModel(){ M=0.5; m=0.2; b=0.1; l=0.3; I=0.006; g=9.81; }
State PendulumModel::derivatives(const State& state, double force) const{
	const double pi=std::acos(-1.0); const double theta=pi+state.theta; const double s=std::sin(theta), c=std::cos(theta);
	const double a11=M+m, a12=m*l*c, a21=m*l*c, a22=I+m*l*l;
	const double rhs1=m*l*s*state.theta_dot*state.theta_dot+force-b*state.x_dot; const double rhs2=-m*g*l*s;
	const double det=a11*a22-a12*a21;
	State d; d.x=state.x_dot; d.x_dot=(a22*rhs1-a12*rhs2)/det; d.theta=state.theta_dot; d.theta_dot=(-a21*rhs1+a11*rhs2)/det; return d; }
LinearModel PendulumModel::linearize() const {
    const double p=I*(M+m)+M*m*l*l; LinearModel lin; lin.A=zeros();
    lin.A[0][1]=1.0; lin.A[1][1]=-(I+m*l*l)*b/p; lin.A[1][2]=(m*m*g*l*l)/p; lin.A[2][3]=1.0;
    lin.A[3][1]=-(m*l*b)/p; lin.A[3][2]=(m*g*l*(M+m))/p;
    lin.B={0.0,(I+m*l*l)/p,0.0,m*l/p}; return lin; }
