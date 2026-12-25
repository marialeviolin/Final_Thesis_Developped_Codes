#include "CostFunction.hpp"

#include <cmath>

namespace
{
// v^T M v con v = [x, x_dot, phi, phi_dot]
double quadraticForm(const Mat4& M, const State& s)
{
    const Vec4 v = toVec(s);
    const Vec4 Mv = multiply(M, v);

    double r = 0.0;
    for (int i = 0; i < 4; ++i)
        r += v[i] * Mv[i];
    return r;
}
}  // namespace

// ----------------------------- QuadraticCost -----------------------------

QuadraticCost::QuadraticCost(const Mat4& Q, double R, const Mat4& Qf) : Q_(Q), R_(R), Qf_(Qf) {}

double QuadraticCost::F(const State& x, double u) const
{
    return 0.5 * (quadraticForm(Q_, x) + R_ * u * u);
}

Vec4 QuadraticCost::dFdx(const State& x, double /*u*/) const
{
    return multiply(Q_, toVec(x));   // Q simetrica: d/dx (1/2 x^T Q x) = Q x
}

double QuadraticCost::dFdu(const State& /*x*/, double u) const
{
    return R_ * u;
}

double QuadraticCost::dFduu(const State& /*x*/, double /*u*/) const
{
    return R_;
}

double QuadraticCost::Phi(const State& xT) const
{
    return 0.5 * quadraticForm(Qf_, xT);
}

Vec4 QuadraticCost::dPhidx(const State& xT) const
{
    return multiply(Qf_, toVec(xT));
}

// ---------------------------- NonQuadraticCost ----------------------------

NonQuadraticCost::NonQuadraticCost(double q0, double q1, double q2, double q3, double R, double r4,
                                   double f0, double f1, double f2, double f3)
    : q0_(q0), q1_(q1), q2_(q2), q3_(q3), R_(R), r4_(r4), f0_(f0), f1_(f1), f2_(f2), f3_(f3)
{
}

double NonQuadraticCost::F(const State& x, double u) const
{
    return 0.5 * (q0_ * x.x * x.x + q1_ * x.x_dot * x.x_dot + q3_ * x.theta_dot * x.theta_dot) +
           q2_ * (1.0 - std::cos(x.theta)) + 0.5 * R_ * u * u + 0.25 * r4_ * u * u * u * u;
}

Vec4 NonQuadraticCost::dFdx(const State& x, double /*u*/) const
{
    return {q0_ * x.x, q1_ * x.x_dot, q2_ * std::sin(x.theta), q3_ * x.theta_dot};
}

double NonQuadraticCost::dFdu(const State& /*x*/, double u) const
{
    return R_ * u + r4_ * u * u * u;
}

double NonQuadraticCost::dFduu(const State& /*x*/, double u) const
{
    return R_ + 3.0 * r4_ * u * u;
}

double NonQuadraticCost::Phi(const State& xT) const
{
    return 0.5 * (f0_ * xT.x * xT.x + f1_ * xT.x_dot * xT.x_dot + f3_ * xT.theta_dot * xT.theta_dot) +
           f2_ * (1.0 - std::cos(xT.theta));
}

Vec4 NonQuadraticCost::dPhidx(const State& xT) const
{
    return {f0_ * xT.x, f1_ * xT.x_dot, f2_ * std::sin(xT.theta), f3_ * xT.theta_dot};
}
