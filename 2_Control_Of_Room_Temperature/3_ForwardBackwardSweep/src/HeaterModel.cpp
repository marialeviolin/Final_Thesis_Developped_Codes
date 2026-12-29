#include "HeaterModel.hpp"

#include <cmath>

    HeaterModel::HeaterModel()
{
    alpha_w = 0.49;     // Heat Transfer Coef Wall (W/m^2K)
    alpha_c = 0.40;     // Heat Transfer Coef Ceiling (W/m^2K)
    alpha_f = 0.70;     // Heat Transfer Coef Floor (W/m^2K)
    alpha_wi = 2.10;     // Heat Transfer Coef Window (W/m^2K)
    alpha_d = 5.70;   // Heat Transfer Coef Door (W/m^2K)
    cp = 1005;    //  [J/kgK]
    rho =1.225; // Density [kg/m^3]
    S_wi=1.5*3; // Area Window [m^2]
    S_wwi=1.5*3; // Area Wall with Window [m^2]
    S_d=2*3; // Area Door [m^2]
    S_dw=1*3; // Area Wall with Door [m^2]
    S_f=3*3; // Area Floor [m^2]
    S_c=3*3; // Area Ceiling [m^2]
    S_w=2*3*3; // Area Remaining Walls [m^2]
    k=alpha_w*(S_wwi+S_dw+S_w)+alpha_c*S_c+alpha_f*S_f+alpha_wi*S_wwi+alpha_d*S_d;
    V=3*3*3; // m^3
}

State HeaterModel::derivative(const State& state, double force) const {
    double A,B;
    B = 1/(rho*V*cp);
    A = -k/(rho*V*cp);
    
    State d;
    d.x=state.x*A+force*B;
    return d;
};

double HeaterModel::JacobianX=9;

