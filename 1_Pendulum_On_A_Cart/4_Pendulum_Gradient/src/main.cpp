#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "ForwardBackwardSweep.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

int main()
{
    // ---------- 1. Datos del problema ----------
    PendulumModel model;

    const Mat4 Q = identity();    // peso del estado en el coste:   F = 1/2 (x^T Q x + R u^2)
    const double R = 1.0;         // peso del control
    const Mat4 Qf = zeros();      // coste terminal  1/2 x(T)^T Qf x(T)  (0: no se penaliza)

    const double dt = 0.005;      // paso de tiempo [s]
    const double T = 100.0;         // horizonte [s]
    const int N = static_cast<int>(std::round(T / dt));

    State x0;                     // estado inicial
    x0.x = 0.0;
    x0.x_dot = 0.0;
    x0.theta = 0.1;               // phi0 = 0.1 rad
    x0.theta_dot = 0.0;

    // ---------- 2. Parametros del metodo ----------
    SweepOptions opt;
    opt.tau0 = 1.0e-3;            // paso inicial
    opt.lineSearch = true;        // true: tau automatico; false: tau fijo (= w / R)
    opt.maxIter = 20000;
    opt.tolControl = 1.0e-3;      // convergencia del control: ||u* - u|| / ||u*||
    opt.verbose = true;
    opt.printEvery = 500;

    // ---------- 3. PASO 1: estimacion inicial del control u(t) = 0 ----------
    const std::vector<double> u0(N, 0.0);

    // ---------- 4. Metodo Forward-Backward completo (pasos 2 a 6 en bucle) ----------
    const SweepResult res = forwardBackwardSweep(model, x0, Q, R, Qf, dt, u0, opt);

    // ---------- 5. Resultados por pantalla ----------
    std::cout << std::setprecision(8);
    std::cout << "\nMotivo de parada: " << res.reason << std::endl;
    std::cout << "Iteraciones: " << res.iterations << std::endl;
    std::cout << "Coste final J = " << res.J << std::endl;
    std::cout << "Error del control ||u* - u|| / ||u*|| = " << res.errU << std::endl;
    std::cout << "Fuerza inicial u(0) = " << res.u[0] << " N" << std::endl;
    std::cout << "Estado final: x = " << res.X[N].x << " m, phi = " << res.X[N].theta << " rad" << std::endl;

    // ---------- 6. Ficheros de resultados (CSV con punto decimal, listos para pgfplots) ----------
    std::ofstream file("results.csv");
    if (!file.is_open())
    {
        std::cerr << "ERROR: no se pudo abrir results.csv (esta abierto en otro programa?)" << std::endl;
        return 1;
    }
    file << std::setprecision(10);
    file << "t,x,xdot,phi,phidot,F,l0,l1,l2,l3\n";
    for (int k = 0; k <= N; ++k)
    {
        const double force = res.u[k < N ? k : N - 1];   // en el ultimo instante se repite la ultima fuerza
        file << k * dt << "," << res.X[k].x << "," << res.X[k].x_dot << ","
             << res.X[k].theta << "," << res.X[k].theta_dot << "," << force << ","
             << res.lambda[k][0] << "," << res.lambda[k][1] << ","
             << res.lambda[k][2] << "," << res.lambda[k][3] << "\n";
    }

    std::ofstream hist("cost_history.csv");
    if (!hist.is_open())
    {
        std::cerr << "ERROR: no se pudo abrir cost_history.csv" << std::endl;
        return 1;
    }
    hist << std::setprecision(10);
    hist << "iter,J,errU,tau\n";
    for (std::size_t i = 0; i < res.Jhist.size(); ++i)
        hist << i << "," << res.Jhist[i] << "," << res.errHist[i] << "," << res.tauHist[i] << "\n";

    std::cout << "Escritos results.csv y cost_history.csv" << std::endl;
    return 0;
}
