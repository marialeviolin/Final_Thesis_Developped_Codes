#include "PendulumModel.hpp"

#include <cmath>

namespace
{
const double kPi = std::acos(-1.0);

// Constantes C1..C12 de la forma canonica de la memoria (Eq. PendulumCaseCanonical),
// con x0 = x, x1 = x_dot, x2 = phi (desviacion respecto a la vertical), x3 = phi_dot:
//
//   x1_dot = f1 = N1 / D1 ,  N1 = C1 u + C2 x3^2 sin x2 + C3 x1 + C4 sin x2 cos x2
//                            D1 = C5 + C6 cos^2 x2
//   x3_dot = f2 = N2 / D2 ,  N2 = C7 u - C8 x1 + C9 x3^2 sin x2 + C10 tan x2
//                            D2 = C11 cos x2 + C12 / cos x2
struct CanonicalConstants
{
    double C1, C2, C3, C4, C5, C6, C7, C8, C9, C10, C11, C12;
};

CanonicalConstants makeConstants(double M, double m, double b, double l, double I, double g)
{
    const double a22 = I + m * l * l;

    CanonicalConstants C;
    C.C1 = a22;
    C.C2 = -a22 * m * l;
    C.C3 = -a22 * b;
    C.C4 = m * m * g * l * l;
    C.C5 = (M + m) * a22;
    C.C6 = -m * m * l * l;
    C.C7 = m * l;
    C.C8 = m * l * b;
    C.C9 = -m * m * l * l;
    C.C10 = (M + m) * m * g * l;
    C.C11 = -m * m * l * l;
    C.C12 = (M + m) * a22;
    return C;
}

// La forma canonica divide por cos(x2): tiene una singularidad (evitable) en x2 = +-90 grados.
// Para que un estado exactamente horizontal no produzca una division por cero se acota |cos|.
double safeCos(double x2)
{
    const double c = std::cos(x2);
    const double cmin = 1.0e-9;
    if (std::fabs(c) >= cmin)
        return c;
    return (c < 0.0) ? -cmin : cmin;
}
}  // namespace

PendulumModel::PendulumModel()
{
    M = 0.5;     // masa del carro [kg]
    m = 0.2;     // masa del pendulo [kg]
    b = 0.1;     // rozamiento del carro [N s/m]
    l = 0.3;     // distancia al centro de masas [m]
    I = 0.006;   // inercia del pendulo [kg m^2]
    g = 9.81;    // gravedad [m/s^2]
}

// ---------------------------------------------------------------------------
// Ecuaciones NO lineales. Con theta = pi + phi, las dos ecuaciones de movimiento
// forman un sistema 2x2 en (x_ddot, theta_ddot) que se resuelve con Cramer.
// ---------------------------------------------------------------------------
State PendulumModel::derivatives(const State& state, double force) const
{
    const double theta = kPi + state.theta;
    const double s = std::sin(theta);
    const double c = std::cos(theta);

    const double a11 = M + m;
    const double a12 = m * l * c;
    const double a21 = m * l * c;
    const double a22 = I + m * l * l;

    const double rhs1 = m * l * s * state.theta_dot * state.theta_dot + force - b * state.x_dot;
    const double rhs2 = -m * g * l * s;

    const double det = a11 * a22 - a12 * a21;

    State d;
    d.x = state.x_dot;
    d.x_dot = (a22 * rhs1 - a12 * rhs2) / det;
    d.theta = state.theta_dot;
    d.theta_dot = (-a21 * rhs1 + a11 * rhs2) / det;
    return d;
}

// ---------------------------------------------------------------------------
// Linealizacion en la vertical (para el LQR)
// ---------------------------------------------------------------------------
LinearModel PendulumModel::linearize() const
{
    const double p = I * (M + m) + M * m * l * l;

    LinearModel lin;
    lin.A = zeros();
    lin.A[0][1] = 1.0;
    lin.A[1][1] = -(I + m * l * l) * b / p;
    lin.A[1][2] = (m * m * g * l * l) / p;
    lin.A[2][3] = 1.0;
    lin.A[3][1] = -(m * l * b) / p;
    lin.A[3][2] = (m * g * l * (M + m)) / p;
    lin.B = {0.0, (I + m * l * l) / p, 0.0, m * l / p};
    return lin;
}

// ---------------------------------------------------------------------------
// Jacobiano df/dX derivado a mano (tabla de la memoria).
//
//   Fila x0_dot = x1  ->  [0, 1, 0, 0]
//   Fila x2_dot = x3  ->  [0, 0, 0, 1]
//   Fila x1_dot = f1 = N1/D1 :
//       df1/dx1 = C3 / D1
//       df1/dx2 = (C2 x3^2 cos x2 + C4 cos 2x2 - f1 D1') / D1 ,   D1' = dD1/dx2 = -2 C6 sin x2 cos x2
//       df1/dx3 = 2 C2 x3 sin x2 / D1
//   Fila x3_dot = f2 = N2/D2 :
//       df2/dx1 = -C8 / D2
//       df2/dx2 = (C9 x3^2 cos x2 + C10 / cos^2 x2 - f2 D2') / D2 ,   D2' = (-C11 + C12 / cos^2 x2) sin x2
//       df2/dx3 = 2 C9 x3 sin x2 / D2
//   La columna de x0 es cero: la dinamica no depende de la posicion del carro.
// ---------------------------------------------------------------------------
Mat4 PendulumModel::jacobianX(const State& state, double force) const
{
    const CanonicalConstants C = makeConstants(M, m, b, l, I, g);

    const double x1 = state.x_dot;
    const double x2 = state.theta;
    const double x3 = state.theta_dot;
    const double u = force;

    const double s = std::sin(x2);
    const double c = safeCos(x2);

    const double D1 = C.C5 + C.C6 * c * c;
    const double D2 = C.C11 * c + C.C12 / c;
    const double N1 = C.C1 * u + C.C2 * x3 * x3 * s + C.C3 * x1 + C.C4 * s * c;
    const double N2 = C.C7 * u - C.C8 * x1 + C.C9 * x3 * x3 * s + C.C10 * s / c;
    const double f1 = N1 / D1;
    const double f2 = N2 / D2;
    const double dD1 = -2.0 * C.C6 * s * c;
    const double dD2 = (-C.C11 + C.C12 / (c * c)) * s;

    Mat4 A = zeros();

    A[0][1] = 1.0;

    A[1][1] = C.C3 / D1;
    A[1][2] = (C.C2 * x3 * x3 * c + C.C4 * std::cos(2.0 * x2) - f1 * dD1) / D1;
    A[1][3] = 2.0 * C.C2 * x3 * s / D1;

    A[2][3] = 1.0;

    A[3][1] = -C.C8 / D2;
    A[3][2] = (C.C9 * x3 * x3 * c + C.C10 / (c * c) - f2 * dD2) / D2;
    A[3][3] = 2.0 * C.C9 * x3 * s / D2;

    return A;
}

// ---------------------------------------------------------------------------
// Jacobiano df/du derivado a mano: u solo aparece (linealmente) en N1 y en N2,
// y los denominadores no dependen de u.
//   df/du = [0, C1/D1, 0, C7/D2]^T
// ---------------------------------------------------------------------------
Vec4 PendulumModel::jacobianU(const State& state, double /*force*/) const
{
    const CanonicalConstants C = makeConstants(M, m, b, l, I, g);

    const double c = safeCos(state.theta);
    const double D1 = C.C5 + C.C6 * c * c;
    const double D2 = C.C11 * c + C.C12 / c;

    return {0.0, C.C1 / D1, 0.0, C.C7 / D2};
}
