#include "ForwardPass.hpp"

#include "Integrator.hpp"

std::vector<State> forwardPass(const HeaterModel& model, const State& x0,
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
// e^T M e, con e = T - T_ref
double quadraticForm(double M, const State& s, double T_ref)
{
    const double e = s.x - T_ref;
    return e * M * e;
}
}  // namespace

double computeCost(const HeaterModel& model, const std::vector<State>& X,
                   const std::vector<double>& u, double Q, double R, double Qf,
                   double T_ref, double dt)
{
    const int N = static_cast<int>(u.size());
    const double u_eq = model.k * (T_ref - model.T_ext);   // potencia que mantiene T_ref

    double J = 0.0;
    for (int k = 0; k < N; ++k)
    {
        // trapecio para 1/2 e^T Q e entre t_k y t_{k+1};  1/2 R (u - u_eq)^2 es constante en el paso
        const double stateTerm = 0.5 * (quadraticForm(Q, X[k], T_ref) + quadraticForm(Q, X[k + 1], T_ref));
        const double du = u[k] - u_eq;
        J += 0.5 * stateTerm + 0.5 * R * du * du;
    }
    J *= dt;

    J += 0.5 * quadraticForm(Qf, X[N], T_ref);   // coste terminal
    return J;
}
