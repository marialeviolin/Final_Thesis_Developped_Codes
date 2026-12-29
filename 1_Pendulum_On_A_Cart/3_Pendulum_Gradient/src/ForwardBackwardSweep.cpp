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

SweepResult forwardBackwardSweep(const PendulumModel& model, const State& x0,
                                 const Mat4& Q, double R, const Mat4& Qf,
                                 double dt, const std::vector<double>& u0,
                                 const SweepOptions& opt)
{
    SweepResult res;
    const int N = static_cast<int>(u0.size());

    // PASO 1: estimacion inicial del control
    std::vector<double> u = u0;
    double tau = opt.tau0;

    if (opt.verbose)
        std::cout << "  iter          J             err_u          tau\n";

    for (int it = 0;; ++it)
    {
        // PASO 2: ecuacion DINAMICA hacia delante (RK4) con el control actual. Se guarda x(t).
        const std::vector<State> X = forwardPass(model, x0, u, dt);
        const double J = computeCost(X, u, Q, R, Qf, dt);

        // PASO 3: ecuacion ADJUNTA hacia atras (RK4). Se guarda lambda(t).
        const std::vector<Vec4> lambda = adjointPass(model, X, u, Q, Qf, dt);

        // PASO 4: ecuacion de CONTROL. g = dH/du y el control que la anula, u*.
        const std::vector<double> g = controlGradient(model, X, lambda, u, R);
        std::vector<double> ustar(N);
        std::vector<double> du(N);
        for (int k = 0; k < N; ++k)
        {
            ustar[k] = u[k] - g[k] / R;   // u* = -R^-1 (df/du)^T lambda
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

        // PASO 6: actualizar el control  u <- u - tau * g  y volver al PASO 2.
        if (!opt.lineSearch)
        {
            for (int k = 0; k < N; ++k)
                u[k] -= tau * g[k];   // tau fijo
        }
        else
        {
            // Se prueba un paso algo mayor que el anterior y se reduce a la mitad hasta que
            // el coste baje de verdad (condicion de Armijo).
            const double gNorm = normL2(g, dt);
            const double g2 = gNorm * gNorm;

            double a = 2.0 * tau;
            std::vector<double> uTrial(N);
            bool accepted = false;
            while (a > opt.tauMin)
            {
                for (int k = 0; k < N; ++k)
                    uTrial[k] = u[k] - a * g[k];

                const std::vector<State> Xt = forwardPass(model, x0, uTrial, dt);
                const double Jt = computeCost(Xt, uTrial, Q, R, Qf, dt);
                if (std::isfinite(Jt) && Jt <= J - opt.armijo * a * g2)
                {
                    accepted = true;
                    break;
                }
                a *= 0.5;
            }
            if (!accepted)
            {
                res.reason = "estancado: no hay un paso que reduzca el coste (limite de precision del gradiente)";
                break;
            }
            u = uTrial;
            tau = a;
        }
    }
    return res;
}
