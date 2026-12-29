#include "Riccati.hpp"

#include <algorithm>
#include <cmath>

namespace
{
// Lado derecho:  A^T P + P A - P B R^-1 B^T P + Q
Mat4 riccatiRhs(const LinearModel& lin, const Mat4& Q, double R, const Mat4& P)
{
    const Vec4 PB = multiply(P, lin.B);                       // P B (P simetrica)
    Mat4 r = add(multiply(transpose(lin.A), P), multiply(P, lin.A));
    r = add(r, scale(-1.0 / R, outer(PB, PB)));               // - P B R^-1 B^T P
    return add(r, Q);
}

double maxAbs(const Mat4& M)
{
    double m = 0.0;
    for (const auto& row : M)
        for (double v : row)
            m = std::max(m, std::fabs(v));
    return m;
}
}  // namespace

Mat4 steadyStateRiccati(const LinearModel& lin, const Mat4& Q, double R)
{
    const double h = 1.0e-3;       // paso del tiempo "hacia atras"
    const int maxSteps = 200000;   // 200 s: de sobra para que converja
    Mat4 P = zeros();

    for (int i = 0; i < maxSteps; ++i)
    {
        const Mat4 k1 = riccatiRhs(lin, Q, R, P);
        const Mat4 k2 = riccatiRhs(lin, Q, R, add(P, scale(0.5 * h, k1)));
        const Mat4 k3 = riccatiRhs(lin, Q, R, add(P, scale(0.5 * h, k2)));
        const Mat4 k4 = riccatiRhs(lin, Q, R, add(P, scale(h, k3)));
        const Mat4 dP = scale(h / 6.0, add(add(k1, scale(2.0, k2)), add(scale(2.0, k3), k4)));
        P = add(P, dP);
        if (maxAbs(dP) < 1.0e-15)   // ya no cambia: P estacionaria
            break;
    }
    return P;
}

double riccatiResidual(const LinearModel& lin, const Mat4& Q, double R, const Mat4& P)
{
    return maxAbs(riccatiRhs(lin, Q, R, P));
}
