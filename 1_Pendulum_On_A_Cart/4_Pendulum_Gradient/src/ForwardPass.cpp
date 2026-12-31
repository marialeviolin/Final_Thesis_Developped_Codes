#include "ForwardPass.hpp"

#include "Integrator.hpp"

std::vector<State> forwardPass(const PendulumModel& model, const State& x0,
                               const std::vector<double>& u, double dt)
{
    const int N = static_cast<int>(u.size());

    std::vector<State> X(N + 1);
    X[0] = x0;
    for (int k = 0; k < N; ++k)
        X[k + 1] = rk4Step(model, X[k], u[k], dt);   // un paso de RK4 con la fuerza u[k]
    return X;
}

namespace
{
// x^T M x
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

double computeCost(const std::vector<State>& X, const std::vector<double>& u,
                   const Mat4& Q, double R, const Mat4& Qf, double dt)
{
    const int N = static_cast<int>(u.size());

    double J = 0.0;
    for (int k = 0; k < N; ++k)
    {
        // trapecio para 1/2 x^T Q x  entre t_k y t_{k+1};  1/2 R u^2 es constante en el paso
        const double stateTerm = 0.5 * (quadraticForm(Q, X[k]) + quadraticForm(Q, X[k + 1]));
        J += 0.5 * stateTerm + 0.5 * R * u[k] * u[k];
    }
    J *= dt;

    J += 0.5 * quadraticForm(Qf, X[N]);   // coste terminal
    return J;
}

std::vector<double> accumulatedCost(const std::vector<State>& X, const std::vector<double>& u,
                                    const Mat4& Q, double R, double dt)
{
    const int N = static_cast<int>(u.size());
    std::vector<double> Jacc(N + 1, 0.0);
    for (int k = 0; k < N; ++k)
    {
        const double stateTerm = 0.5 * (quadraticForm(Q, X[k]) + quadraticForm(Q, X[k + 1]));
        Jacc[k + 1] = Jacc[k] + dt * (0.5 * stateTerm + 0.5 * R * u[k] * u[k]);
    }
    return Jacc;
}