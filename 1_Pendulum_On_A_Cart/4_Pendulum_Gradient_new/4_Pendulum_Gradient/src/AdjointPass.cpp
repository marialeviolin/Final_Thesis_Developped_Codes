#include "AdjointPass.hpp"

#include <algorithm>


namespace
{
Vec4 adjointRhs(const PendulumModel& model, const CostFunction& cost, const State& x, double u,
                const Vec4& lambda)
{
    const Mat4 At = transpose(model.jacobianX(x, u));
    const Vec4 dFdx = cost.dFdx(x, u);
    const Vec4 Atl = multiply(At, lambda);

    Vec4 r;
    for (int i = 0; i < 4; ++i)
        r[i] = -dFdx[i] - Atl[i];
    return r;
}

Vec4 axpy(const Vec4& l, double h, const Vec4& k)
{
    Vec4 r;
    for (int i = 0; i < 4; ++i)
        r[i] = l[i] + h * k[i];
    return r;
}

State midState(const State& a, const State& b)
{
    return 0.5 * (a + b);
}
}  // namespace

std::vector<Vec4> adjointPass(const PendulumModel& model, const std::vector<State>& X,
                              const std::vector<double>& u, const CostFunction& cost,
                              double dt)
{
    const int N = static_cast<int>(u.size());

    std::vector<Vec4> lambda(N + 1);
    lambda[N] = cost.dPhidx(X[N]);

    for (int k = N - 1; k >= 0; --k)
    {
        const State xa = X[k + 1];
        const State xm = midState(X[k], X[k + 1]);
        const State xb = X[k];
        const Vec4& l1 = lambda[k + 1];

        const Vec4 k1 = adjointRhs(model, cost, xa, u[k], l1);
        const Vec4 k2 = adjointRhs(model, cost, xm, u[k], axpy(l1, -0.5 * dt, k1));
        const Vec4 k3 = adjointRhs(model, cost, xm, u[k], axpy(l1, -0.5 * dt, k2));
        const Vec4 k4 = adjointRhs(model, cost, xb, u[k], axpy(l1, -dt, k3));

        for (int i = 0; i < 4; ++i)
            lambda[k][i] = l1[i] - dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return lambda;
}

std::vector<double> controlGradient(const PendulumModel& model, const std::vector<State>& X,
                                    const std::vector<Vec4>& lambda,
                                    const std::vector<double>& u, const CostFunction& cost)
{
    const int N = static_cast<int>(u.size());

    std::vector<double> g(N);
    for (int k = 0; k < N; ++k)
    {
        const State xm = midState(X[k], X[k + 1]);
        const Vec4 B = model.jacobianU(xm, u[k]);

        double Btl = 0.0;
        for (int i = 0; i < 4; ++i)
            Btl += B[i] * 0.5 * (lambda[k][i] + lambda[k + 1][i]);

        const double Fu = 0.5 * (cost.dFdu(X[k], u[k]) + cost.dFdu(X[k + 1], u[k]));

        g[k] = Fu + Btl;
    }
    return g;
}

std::vector<double> solveControlEquation(const std::vector<State>& X, const std::vector<double>& u,
                                         const std::vector<double>& g, const CostFunction& cost)
{
    const int N = static_cast<int>(u.size());

    std::vector<double> ustar(N);
    for (int k = 0; k < N; ++k)
    {
        const State xm = midState(X[k], X[k + 1]);
        const double Fuu = std::max(cost.dFduu(xm, u[k]), 1.0e-12);
        ustar[k] = u[k] - g[k] / Fuu;
    }
    return ustar;
}
