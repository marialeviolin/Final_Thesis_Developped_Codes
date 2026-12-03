#include "AdjointPass.hpp"
#include "Jacobian.hpp"

// lambda' = -Q x - A(x,u)^T lambda
static Vec4 adjointRhs(const PendulumModel& model, const State& x, double u,
                       const Mat4& Q, const Vec4& lambda)
{
    const Mat4 At = transpose(jacobianX(model, x, u));
    const Vec4 Qx = multiply(Q, toVec(x));
    const Vec4 Atl = multiply(At, lambda);
    Vec4 r;
    for (int i = 0; i < 4; ++i) r[i] = -Qx[i] - Atl[i];
    return r;
}

static State midState(const State& a, const State& b) { return 0.5 * (a + b); }

std::vector<Vec4> adjointPass(const PendulumModel& model, const std::vector<State>& X,
                              const std::vector<double>& u, const Mat4& Q,
                              const Mat4& Qf, double dt)
{
    const int N = static_cast<int>(u.size());
    std::vector<Vec4> lambda(N + 1);
    lambda[N] = multiply(Qf, toVec(X[N]));                  // condicion final

    for (int k = N - 1; k >= 0; --k)
    {
        // RK4 hacia atras: de t_{k+1} a t_k (el paso es -dt)
        const State xa = X[k + 1], xm = midState(X[k], X[k + 1]), xb = X[k];
        const Vec4& l1 = lambda[k + 1];
        auto lamPlus = [](const Vec4& l, double h, const Vec4& k_) {
            Vec4 r; for (int i = 0; i < 4; ++i) r[i] = l[i] + h * k_[i]; return r; };

        const Vec4 k1 = adjointRhs(model, xa, u[k], Q, l1);
        const Vec4 k2 = adjointRhs(model, xm, u[k], Q, lamPlus(l1, -0.5 * dt, k1));
        const Vec4 k3 = adjointRhs(model, xm, u[k], Q, lamPlus(l1, -0.5 * dt, k2));
        const Vec4 k4 = adjointRhs(model, xb, u[k], Q, lamPlus(l1, -dt, k3));
        for (int i = 0; i < 4; ++i)
            lambda[k][i] = l1[i] - dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return lambda;
}

std::vector<double> controlGradient(const PendulumModel& model, const std::vector<State>& X,
                                    const std::vector<Vec4>& lambda,
                                    const std::vector<double>& u, double R)
{
    const int N = static_cast<int>(u.size());
    std::vector<double> g(N);
    for (int k = 0; k < N; ++k)
    {
        const State xm = midState(X[k], X[k + 1]);
        const Vec4 B = jacobianU(model, xm, u[k]);
        double Btl = 0.0;
        for (int i = 0; i < 4; ++i) Btl += B[i] * 0.5 * (lambda[k][i] + lambda[k + 1][i]);
        g[k] = R * u[k] + Btl;
    }
    return g;
}
