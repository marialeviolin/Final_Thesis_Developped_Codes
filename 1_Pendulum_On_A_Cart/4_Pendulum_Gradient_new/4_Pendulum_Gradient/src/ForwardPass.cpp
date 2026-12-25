#include "ForwardPass.hpp"

#include "Integrator.hpp"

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
                   const CostFunction& cost, double dt)
{
    const int N = static_cast<int>(u.size());

    double J = 0.0;
    for (int k = 0; k < N; ++k)
        J += 0.5 * (cost.F(X[k], u[k]) + cost.F(X[k + 1], u[k]));
    J *= dt;

    J += cost.Phi(X[N]);
    return J;
}
