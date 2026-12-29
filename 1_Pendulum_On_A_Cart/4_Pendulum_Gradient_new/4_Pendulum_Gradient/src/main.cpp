// Metodo Forward-Backward (gradiente) para UN SOLO horizonte T (practico hasta T ~ 1 s; para tiempos
// largos usa main_windows.cpp).
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "CostFunction.hpp"
#include "ForwardBackwardSweep.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

int main()
{
    PendulumModel model;

    // ---------- 1. Datos del problema ----------
    const double dt = 0.005;                       // paso de tiempo [s]
    const double T = 60.0;                          // horizonte [s]
    const int N = static_cast<int>(std::round(T / dt));

    State x0;
    x0.x = 0.0;
    x0.x_dot = 0.0;
    x0.theta = 0.1;                                // phi inicial [rad]
    x0.theta_dot = 0.0;

    // ---------- 2. Coste: J = int 1/2 (x^T Q x + R u^2) dt + 1/2 x(T)^T Qf x(T) ----------
    const Mat4 Q = identity();
    const double R = 1.0;
    Mat4 Qf = zeros();                             // sin coste terminal. Ej.: Qf[2][2] = 10.0;
    const QuadraticCost cost(Q, R, Qf);
    // Coste no cuadratico (ejemplo): sustituye la linea anterior por
    //   const NonQuadraticCost cost;

    // ---------- 3. Parametros del metodo ----------
    SweepOptions opt;
    opt.tau0 = 1.0e-3;
    opt.lineSearch = true;
    opt.maxIter = 20000;
    opt.tolControl = 1.0e-3;
    opt.verbose = true;
    opt.printEvery = 500;

    // ---------- 4. Resolver ----------
    const std::vector<double> u0(N, 0.0);          // PASO 1: estimacion inicial u = 0
    const SweepResult res = forwardBackwardSweep(model, x0, cost, dt, u0, opt);

    std::cout << std::setprecision(8);
    std::cout << "\nMotivo de parada: " << res.reason << std::endl;
    std::cout << "Iteraciones: " << res.iterations << std::endl;
    std::cout << "Coste final J = " << res.J << std::endl;
    std::cout << "Fuerza inicial u(0) = " << res.u[0] << " N" << std::endl;
    std::cout << "Estado final: x = " << res.X[N].x << " m, phi = " << res.X[N].theta << " rad" << std::endl;

    // ---------- 5. Resultados a fichero ----------
    std::ofstream file("results.csv");
    std::ofstream hist("cost_history.csv");
    if (!file.is_open() || !hist.is_open())
    {
        std::cerr << "ERROR: no se pudo abrir results.csv o cost_history.csv" << std::endl;
        return 1;
    }
    file << std::setprecision(10);
    hist << std::setprecision(10);
    file << "t,x,xdot,phi,phidot,F,l0,l1,l2,l3\n";
    for (int k = 0; k <= N; ++k)
    {
        const double uk = (k < N) ? res.u[k] : res.u[N - 1];   // en t = T se repite la ultima fuerza
        file << k * dt << "," << res.X[k].x << "," << res.X[k].x_dot << "," << res.X[k].theta << ","
             << res.X[k].theta_dot << "," << uk << "," << res.lambda[k][0] << "," << res.lambda[k][1] << ","
             << res.lambda[k][2] << "," << res.lambda[k][3] << "\n";
    }
    hist << "iter,J,errU,tau\n";
    for (std::size_t i = 0; i < res.Jhist.size(); ++i)
        hist << i << "," << res.Jhist[i] << "," << res.errHist[i] << "," << res.tauHist[i] << "\n";
    std::cout << "Escritos results.csv y cost_history.csv" << std::endl;
    return 0;
}
