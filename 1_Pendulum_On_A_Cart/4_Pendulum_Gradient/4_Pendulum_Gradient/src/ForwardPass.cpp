#include "ForwardPass.hpp"
#include "Integrator.hpp"
#include "Jacobian.hpp"

std::vector<State> forwardPass(const PendulumModel& model, const State& x0,
                               const std::vector<double>& u, double dt)
{
    const int N = static_cast<int>(u.size());
    std::vector<State> X(N + 1);
    X[0] = x0;
    for (int k = 0; k < N; ++k)
        X[k + 1] = rk4Step(model, X[k], u[k], dt);
    return X;
}

double computeCost(const std::vector<State>& X, const std::vector<double>& u,
                   const Mat4& Q, double R, const Mat4& Qf, double dt)
{
    const int N = static_cast<int>(u.size());
    auto quad = [](const Mat4& M, const Vec4& v) {
        const Vec4 Mv = multiply(M, v);
        double s = 0.0;
        for (int i = 0; i < 4; ++i) s += v[i] * Mv[i];
        return s;
    };
    double J = 0.0;
    for (int k = 0; k < N; ++k)
        J += 0.5 * (quad(Q, toVec(X[k])) + R * u[k] * u[k]);
    J *= dt;
    J += 0.5 * quad(Qf, toVec(X[N]));
    return J;
}
