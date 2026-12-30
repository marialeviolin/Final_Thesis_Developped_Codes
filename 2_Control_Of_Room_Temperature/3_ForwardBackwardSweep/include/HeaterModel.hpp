#pragma once

#include "State.hpp"

// Modelo térmico de la sala (un solo estado: temperatura del aire)
//   rho*V*cp * dT/dt = u - k*(T - T_ext)
//   dT/dt = A*T + B*u + C
class HeaterModel
{
public:
    HeaterModel();

    // Devuelve la derivada de la temperatura dT/dt [K/s]
    // power: potencia del calefactor [W]
    State derivative(const State& state, double power) const;

    double JacobianX;   // df/dT = A  [1/s]
    double JacobianU;   // df/du = B  [K/J]

    double k;           // Coeficiente global de pérdidas sum(U_i*S_i) [W/K]
    double T_ext;       // Temperatura exterior [K]
        // Coeficientes de la ecuación de estado
    double A, B, C;

private:
    // Transmitancias térmicas U [W/m^2K] (CTE DB-HE, tabla 3.1.1.a, zona C)
    double U_w, U_c, U_f, U_wi, U_d;
    // Superficies [m^2]
    double S_wi, S_wwi, S_d, S_dw, S_f, S_c, S_w;
    // Aire de la sala
    double cp, rho, V;

};