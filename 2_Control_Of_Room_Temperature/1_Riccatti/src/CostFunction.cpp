#include "CostFunction.hpp"

double stageCost(const HeaterModel& model, const State& state, double power,
                 double Q, double R, double T_ref)
{
    const double u_eq = model.k * (T_ref - model.T_ext);   // potencia que mantiene T_ref
    const double e  = state.x - T_ref;                      // error de temperatura [K]
    const double du = power - u_eq;                         // desviación de potencia [W]
    return 0.5 * Q * e * e + 0.5 * R * du * du;
}