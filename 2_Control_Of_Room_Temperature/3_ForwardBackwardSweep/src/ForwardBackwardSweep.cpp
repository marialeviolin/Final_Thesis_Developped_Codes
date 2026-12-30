#include "ForwardBackwardSweep.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

#include "AdjointPass.hpp"
#include "ForwardPass.hpp"

namespace
{
// Norma L2 en el tiempo de una senal discreta:  sqrt( dt * sum v_k^2 )
double normL2(const std::vector<double>& v, double dt)
{
    double s = 0.0;
    for (double vi : v)
        s += vi * vi;
    return std::sqrt(dt * s);
}
}  // namespace

SweepResult forwardBackwardSweep(const HeaterModel& model, const State& x0,
                                 double Q, double R, double Qf, double T_ref,
                                 double dt, const std::vector<double>& u0,
                                 const SweepOptions& opt)
{
    SweepResult res;
    const int N = static_cast<int>(u0.size());

    // PASO 1: estimacion inicial del control (dentro de los limites del calefactor)
    std::vector<double> u = u0;
    for (int k = 0; k < N; ++k)
        u[k] = std::clamp(u[k], opt.uMin, opt.uMax);
    const double tau = opt.tau0;   // paso fijo

    if (opt.verbose)
        std::cout << "  iter          J             err_u          tau\n";

    for (int it = 0;; ++it)
    {
        // PASO 2: ecuacion DINAMICA hacia delante (RK4) con el control actual. Se guarda x(t).
        const std::vector<State> X = forwardPass(model, x0, u, dt);
        
        const double J = computeCost(model, X, u, Q, R, Qf, T_ref, dt);

        // PASO 3: ecuacion ADJUNTA hacia atras (RK4). Se guarda lambda(t).
        const std::vector<double> lambda = adjointPass(model, X, u, Q, Qf, T_ref, dt);

        // PASO 4: ecuacion de CONTROL. g = dH/du y el control admisible que minimiza H, u*.
        const std::vector<double> g = controlGradient(model, lambda, u, R, T_ref);
        std::vector<double> ustar(N);
        std::vector<double> du(N);
        for (int k = 0; k < N; ++k)
        {
            // u* = u_eq - R^-1 B lambda, recortado a [uMin, uMax]
            ustar[k] = std::clamp(u[k] - g[k] / R, opt.uMin, opt.uMax);
            du[k] = ustar[k] - u[k];
        }
        const double err = normL2(du, dt) / std::max(normL2(ustar, dt), 1.0e-12);

        // Se guarda el estado actual del metodo (siempre corresponde al control u actual)
        res.u = u;
        res.X = X;
        res.lambda = lambda;
        res.J = J;
        res.errU = err;
        res.iterations = it;
        res.Jhist.push_back(J);
        res.errHist.push_back(err);
        res.tauHist.push_back(tau);
        res.Jcumulated.push_back(J);

        const bool convergedNow = err < opt.tolControl;
        const bool lastIter = it >= opt.maxIter;
        if (opt.verbose && (it % opt.printEvery == 0 || convergedNow || lastIter))
            std::cout << std::setw(7) << it << "   " << std::setw(12) << std::setprecision(8) << J
                      << "   " << std::setw(12) << std::setprecision(4) << err << "   "
                      << std::setw(10) << tau << std::endl;

        // PASO 5: el control u* de la ecuacion de control coincide con la estimacion u?
        if (convergedNow)
        {
            res.converged = true;
            res.reason = "el control converge (||u* - u|| / ||u*|| < tolControl)";
            break;
        }
        if (lastIter)
        {
            res.reason = "numero maximo de iteraciones";
            break;
        }

        // PASO 6: nuevo control con paso fijo, recortado a los limites del calefactor
        for (int k = 0; k < N; ++k)
            u[k] = std::clamp(u[k] - tau * g[k], opt.uMin, opt.uMax);
    }
    return res;
}
