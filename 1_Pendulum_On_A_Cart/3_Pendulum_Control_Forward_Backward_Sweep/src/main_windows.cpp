// Forward-Backward en VENTANAS CORTAS encadenadas (por ejemplo 120 s = 1200 ventanas de 0.1 s).
//
// En cada ventana se resuelve el problema de control optimo de horizonte corto Tw con el metodo
// Forward-Backward, partiendo del estado en el que acabo la ventana anterior:
//
//     ventana w:   x(w Tw) = estado final de la ventana w-1   ->   forwardBackwardSweep   ->   u(t) de la ventana
//
// IMPORTANTE: cada ventana necesita un COSTE TERMINAL Phi = 1/2 x(T)^T Qf x(T). Sin el, el problema de 0.1 s
// solo mira 0.1 s hacia delante y el pendulo acaba cayendo (comprobado: con Qf = 0 el angulo termina en pi).
// Con Qf = P (solucion estacionaria de la Riccati del modelo linealizado) cada ventana "sabe" cuanto
// cuesta llevar el estado final a 0 con horizonte infinito, y el resultado es el LQR.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "CostFunction.hpp"
#include "ForwardBackwardSweep.hpp"
#include "Integrator.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "Riccati.hpp"
#include "State.hpp"

int main()
{
    // ---------- 1. Datos del problema ----------
    PendulumModel model;

    const double dt = 0.005;       // paso de tiempo [s]
    const double Tw = 0.1;         // duracion de cada ventana [s]
    const double Ttotal = 120.0;   // tiempo total [s]  (2 minutos)
    const int N = static_cast<int>(std::round(Tw / dt));          // pasos por ventana
    const int W = static_cast<int>(std::round(Ttotal / Tw));      // numero de ventanas

    State x0;
    x0.x = 0.0;
    x0.x_dot = 0.0;
    x0.theta = 0.1;
    x0.theta_dot = 0.0;

    // ---------- 2. Coste (el mismo en todas las ventanas) ----------
    const Mat4 Q = identity();
    const double R = 1.0;
    const Mat4 P = steadyStateRiccati(model.linearize(), Q, R);   // Riccati estacionaria (modelo linealizado)
    const Mat4 Qf = P;             // coste terminal de cada ventana. Prueba tambien zeros(): el pendulo cae.
    const QuadraticCost cost(Q, R, Qf);

    // ---------- 3. Parametros del metodo (en cada ventana) ----------
    SweepOptions opt;
    opt.tau0 = 1.0e-3;
    opt.lineSearch = true;
    opt.maxIter = 20000;
    opt.tolControl = 1.0e-3;
    opt.verbose = false;

    // ---------- 4. Ventanas encadenadas ----------
    std::ofstream file("results_windows.csv");
    std::ofstream hist("windows_history.csv");
    if (!file.is_open() || !hist.is_open())
    {
        std::cerr << "ERROR: no se pudo abrir results_windows.csv o windows_history.csv" << std::endl;
        return 1;
    }
    file << std::setprecision(10);
    hist << std::setprecision(10);
    file << "t,x,xdot,phi,phidot,F\n";
    hist << "window,iterations,J,converged\n";

    State x = x0;
    std::vector<double> u(N, 0.0);   // estimacion inicial de la primera ventana: u = 0
    int notConverged = 0;
    long totalIter = 0;
    int maxIter = 0;
    double maxPhi = 0.0;
    std::vector<double> uAll;        // fuerza aplicada en todo el tiempo (para comparar con el LQR)
    std::vector<State> xAll;

    for (int w = 0; w < W; ++w)
    {
        const SweepResult res = forwardBackwardSweep(model, x, cost, dt, u, opt);

        if (!res.converged)
            ++notConverged;
        totalIter += res.iterations;
        maxIter = std::max(maxIter, res.iterations);

        for (int k = 0; k < N; ++k)
        {
            const double t = w * Tw + k * dt;
            file << t << "," << res.X[k].x << "," << res.X[k].x_dot << "," << res.X[k].theta << ","
                 << res.X[k].theta_dot << "," << res.u[k] << "\n";
            xAll.push_back(res.X[k]);
            uAll.push_back(res.u[k]);
            maxPhi = std::max(maxPhi, std::fabs(res.X[k].theta));
        }
        hist << w << "," << res.iterations << "," << res.J << "," << (res.converged ? 1 : 0) << "\n";

        x = res.X[N];     // el estado final de esta ventana es el inicial de la siguiente
        u = res.u;        // y su control sirve de estimacion inicial de la siguiente

        if (!std::isfinite(x.theta))
        {
            std::cerr << "ERROR: el estado ya no es finito en la ventana " << w << std::endl;
            return 1;
        }
        if (w % 100 == 0 || w == W - 1)
            std::cout << "ventana " << std::setw(4) << w << "  t = " << std::setw(6) << (w + 1) * Tw
                      << " s  phi = " << std::setw(12) << x.theta << "  x = " << std::setw(12) << x.x
                      << "  iteraciones = " << res.iterations << std::endl;
    }
    file << W * Tw << "," << x.x << "," << x.x_dot << "," << x.theta << "," << x.theta_dot << "," << uAll.back() << "\n";

    // ---------- 5. Referencia: LQR en lazo cerrado u = -K x, K = R^-1 B^T P ----------
    const Vec4 PB = multiply(P, model.linearize().B);
    State s = x0;
    double maxPhiLqr = 0.0;
    double maxDiffPhi = 0.0;
    double maxDiffU = 0.0;
    double maxU = 0.0;
    for (std::size_t k = 0; k < uAll.size(); ++k)
    {
        const double uLqr = -(PB[0] * s.x + PB[1] * s.x_dot + PB[2] * s.theta + PB[3] * s.theta_dot) / R;
        maxPhiLqr = std::max(maxPhiLqr, std::fabs(s.theta));
        maxDiffPhi = std::max(maxDiffPhi, std::fabs(xAll[k].theta - s.theta));
        maxDiffU = std::max(maxDiffU, std::fabs(uAll[k] - uLqr));
        maxU = std::max(maxU, std::fabs(uLqr));
        s = rk4Step(model, s, uLqr, dt);
    }

    std::cout << std::setprecision(6);
    std::cout << "\nVentanas: " << W << " de " << Tw << " s (" << N << " pasos); sin converger: " << notConverged << "\n";
    std::cout << "Iteraciones por ventana: media " << static_cast<double>(totalIter) / W << ", maxima " << maxIter << "\n";
    std::cout << "Estado final (t = " << Ttotal << " s): x = " << x.x << " m, phi = " << x.theta << " rad\n";
    std::cout << "max |phi| por ventanas = " << maxPhi << ",  por LQR en lazo cerrado = " << maxPhiLqr << "\n";
    std::cout << "Diferencia con el LQR en lazo cerrado:  max|dphi| = " << maxDiffPhi << " rad,  max|du| = "
              << maxDiffU << " N (fuerza maxima del LQR " << maxU << " N)" << std::endl;
    std::cout << "Escritos results_windows.csv y windows_history.csv" << std::endl;
    return 0;
}
