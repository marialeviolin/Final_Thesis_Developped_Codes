#include "HeaterModel.hpp"

HeaterModel::HeaterModel()
{
    // Transmitancias térmicas U [W/m^2K] (CTE DB-HE, tabla 3.1.1.a, zona C)
    U_w  = 0.49;    // Muros
    U_c  = 0.40;    // Cubierta
    U_f  = 0.70;    // Suelo (contacto con terreno)
    U_wi = 2.10;    // Ventana
    U_d  = 5.70;    // Puerta

    // Superficies [m^2] (sala de 3x3x3 m)
    S_wi  = 1.5 * 3;   // Ventana
    S_wwi = 1.5 * 3;   // Parte opaca de la pared con ventana
    S_d   = 2 * 3;     // Puerta
    S_dw  = 1 * 3;     // Parte opaca de la pared con puerta
    S_f   = 3 * 3;     // Suelo
    S_c   = 3 * 3;     // Techo
    S_w   = 2 * 3 * 3; // Las otras dos paredes

    // Aire
    cp  = 1005;        // [J/kgK]
    rho = 1.225;       // [kg/m^3]
    V   = 3 * 3 * 3;   // [m^3]

    T_ext = 270.0;     // [K]

    // Coeficiente global de pérdidas [W/K]
    k = U_w * (S_wwi + S_dw + S_w) + U_c * S_c + U_f * S_f + U_wi * S_wi + U_d * S_d;

    // Coeficientes de dT/dt = A*T + B*u + C (se calculan después de k, rho, V y cp)
    const double Cth = rho * V * cp;   // Capacidad térmica del aire [J/K]
    A = -k / Cth;
    B = 1.0 / Cth;
    C = k * T_ext / Cth;

    JacobianX = A;
    JacobianU = B;
}

State HeaterModel::derivative(const State& state, double power) const
{
    State d;
    d.x = A * state.x + B * power + C;
    return d;
}