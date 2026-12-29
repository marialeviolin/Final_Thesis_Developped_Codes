#include "AdjointPass.hpp"

namespace
{
// lambda_dot = -Q (T - T_ref) - (df/dT) lambda
double adjointRhs(const HeaterModel& model, const State& x, double /*u*/,
                  double Q, double T_ref, double lambda)
{
    return -Q * (x.x - T_ref) - model.JacobianX * lambda;
}
}

std::vector<double> adjointPass(const HeaterModel& model, const std::vector<State>& X,
                                const std::vector<double>& u, double Q, double Qf,
                                double T_ref, double dt)
{
    const int N = static_cast<int>(u.size());      // X tiene N+1 elementos
    std::vector<double> lambda(N + 1);
    lambda[N] = Qf * (X[N].x - T_ref);             // condición final

    // Integración hacia atrás: lambda(t - dt) = lambda(t) - dt * lambda_dot
    for (int i = N - 1; i >= 0; --i)
    {
        const State xm{0.5 * (X[i].x + X[i + 1].x)};   // estado en el punto medio
        const double l  = lambda[i + 1];
        const double k1 = adjointRhs(model, X[i + 1], u[i], Q, T_ref, l);
        const double k2 = adjointRhs(model, xm,       u[i], Q, T_ref, l - 0.5 * dt * k1);
        const double k3 = adjointRhs(model, xm,       u[i], Q, T_ref, l - 0.5 * dt * k2);
        const double k4 = adjointRhs(model, X[i],     u[i], Q, T_ref, l - dt * k3);
        lambda[i] = l - (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    }
    return lambda;
}

std::vector<double> controlGradient(const HeaterModel& model,
                                    const std::vector<double>& lambda,
                                    const std::vector<double>& u,
                                    double R, double T_ref)
{
    const int N = static_cast<int>(u.size());
    const double u_eq = model.k * (T_ref - model.T_ext);   // potencia que mantiene T_ref

    std::vector<double> g(N);
    for (int k = 0; k < N; ++k)
    {
        // dH/du = R (u - u_eq) + B * lambda (lambda promediado en el intervalo)
        g[k] = R * (u[k] - u_eq) + 0.5 * (lambda[k] + lambda[k + 1]) * model.JacobianU;
    }
    return g;
}