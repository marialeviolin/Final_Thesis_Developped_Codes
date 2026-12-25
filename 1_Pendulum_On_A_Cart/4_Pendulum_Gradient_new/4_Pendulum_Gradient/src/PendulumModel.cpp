#include "PendulumModel.hpp"

#include <cmath>

namespace
{
const double kPi = 3.14159265358979323846;

// cos(x) con la magnitud acotada por abajo (evita dividir entre 0 en phi = pi/2)
double safeCos(double x2)
{
    const double c = std::cos(x2);
    const double cmin = 1.0e-9;
    if (std::fabs(c) >= cmin)
        return c;
    return (c < 0.0) ? -cmin : cmin;
}

// Constantes C1..C12 de la forma canonica del informe (x2 = theta = pi + phi)
struct CanonicalConstants
{
    double C1, C2, C3, C4, C5, C6, C7, C8, C9, C10, C11, C12;
};

CanonicalConstants makeConstants(double M, double m, double b, double l, double I, double g)
{
    const double a22 = I + m * l * l;
    CanonicalConstants C;
    C.C1 = a22;
    C.C2 = a22 * m * l;
    C.C3 = -a22 * b;
    C.C4 = m * m * g * l * l;
    C.C5 = (M + m) * a22;
    C.C6 = -m * m * l * l;
    C.C7 = m * l;
    C.C8 = m * l * b;
    C.C9 = m * m * l * l;
    C.C10 = (M + m) * m * g * l;
    C.C11 = m * m * l * l;
    C.C12 = -(M + m) * a22;
    return C;
}
}  // namespace

PendulumModel::PendulumModel() : M(0.5), m(0.2), b(0.1), l(0.3), I(0.006), g(9.81) {}

State PendulumModel::derivatives(const State& state, double force) const
{
    const CanonicalConstants C = makeConstants(M, m, b, l, I, g);
    const double x1 = state.x_dot;
    const double x2 = kPi + state.theta;   // theta = pi + phi
    const double x3 = state.theta_dot;
    const double u = force;

    const double s = std::sin(x2);
    const double c = safeCos(x2);

    const double f1 = (C.C1 * u + C.C2 * x3 * x3 * s + C.C3 * x1 + C.C4 * s * c) / (C.C5 + C.C6 * c * c);
    const double f2 = (C.C7 * u - C.C8 * x1 + C.C9 * x3 * x3 * s + C.C10 * s / c) / (C.C11 * c + C.C12 / c);

    State d;
    d.x = x1;
    d.x_dot = f1;
    d.theta = x3;
    d.theta_dot = f2;
    return d;
}

Mat4 PendulumModel::jacobianX(const State& state, double force) const
{
    const CanonicalConstants C = makeConstants(M, m, b, l, I, g);
    const double x1 = state.x_dot;
    const double x2 = kPi + state.theta;
    const double x3 = state.theta_dot;
    const double u = force;

    const double s = std::sin(x2);
    const double c = safeCos(x2);
    const double D1 = C.C5 + C.C6 * c * c;
    const double D2 = C.C11 * c + C.C12 / c;
    const double N1 = C.C1 * u + C.C2 * x3 * x3 * s + C.C3 * x1 + C.C4 * s * c;
    const double N2 = C.C7 * u - C.C8 * x1 + C.C9 * x3 * x3 * s + C.C10 * s / c;

    Mat4 A = zeros();
    A[0][1] = 1.0;
    A[2][3] = 1.0;
    A[1][1] = C.C3 / D1;
    A[1][2] = ((C.C2 * x3 * x3 * c + C.C4 * std::cos(2.0 * x2)) * D1 + 2.0 * C.C6 * N1 * s * c) / (D1 * D1);
    A[1][3] = 2.0 * C.C2 * x3 * s / D1;
    A[3][1] = -C.C8 / D2;
    A[3][2] = ((C.C9 * x3 * x3 * c + C.C10 / (c * c)) * D2 - N2 * (-C.C11 + C.C12 / (c * c)) * s) / (D2 * D2);
    A[3][3] = 2.0 * C.C9 * x3 * s / D2;
    return A;
}

Vec4 PendulumModel::jacobianU(const State& state, double /*force*/) const
{
    const CanonicalConstants C = makeConstants(M, m, b, l, I, g);
    const double x2 = kPi + state.theta;
    const double c = safeCos(x2);
    const double D1 = C.C5 + C.C6 * c * c;
    const double D2 = C.C11 * c + C.C12 / c;
    return {0.0, C.C1 / D1, 0.0, C.C7 / D2};
}
