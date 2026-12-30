#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "ForwardBackwardSweep.hpp"
#include "HeaterModel.hpp"
#include "State.hpp"

int main()
{
    // ---------- 1. Datos del problema ----------
    HeaterModel model;

    const double Q = 1.0;    // peso del estado en el coste:   F = 1/2 (x^T Q x + R u^2)
    const double R = 1.0 / (2000.0 * 2000.0); ;         // peso del control
    const double Qf = 100;      // coste terminal  1/2 x(T)^T Qf x(T)  (0: no se penaliza)

    const double dt = 1;      // paso de tiempo [s]
    const double T = 900.0;         // horizonte [s]
    const int N = static_cast<int>(std::round(T / dt));
    double J=0.0;

    State x0;                     // estado inicial
    x0.x = 270.0;


    // ---------- 2. Parametros del metodo ----------
    SweepOptions opt;
    opt.tau0 = 5.0e3;         // true: tau automatico; false: tau fijo (= w / R)
    opt.maxIter = 20000;
    opt.tolControl = 1.0e-3;      // convergencia del control: ||u* - u|| / ||u*||
    opt.verbose = true;
    opt.printEvery = 500;

    double T_ref=290.0;

    // ---------- 3. PASO 1: estimacion inicial del control u(t) = 0 ----------
    const std::vector<double> u0(N, 0.0);

    // ---------- 4. Metodo Forward-Backward completo (pasos 2 a 6 en bucle) ----------
    const SweepResult res = forwardBackwardSweep(model, x0, Q, R, Qf, T_ref, dt, u0, opt);


    // ---------- 5. Resultados por pantalla ----------
    std::cout << std::setprecision(8);
    std::cout << "\nMotivo de parada: " << res.reason << std::endl;
    std::cout << "Iteraciones: " << res.iterations << std::endl;
    std::cout << "Coste final J = " << res.J << std::endl;
    std::cout << "Error del control ||u* - u|| / ||u*|| = " << res.errU << std::endl;
    std::cout << "Fuerza inicial u(0) = " << res.u[0] << " N" << std::endl;
    std::cout << "Estado final: x = " << res.X[N].x << " K" << std::endl;

    // ---------- 6. Ficheros de resultados (CSV con punto decimal, listos para pgfplots) ----------
    std::ofstream file("results.csv");
    if (!file.is_open())
    {
        std::cerr << "ERROR: no se pudo abrir results.csv (esta abierto en otro programa?)" << std::endl;
        return 1;
    }
    file << std::setprecision(10);
        file << "t,T,P,l,J,E\n";

    const double u_eq = model.k * (T_ref - model.T_ext);
    J = 0.0;          // coste acumulado  int( 1/2 Q e^2 + 1/2 R (u - u_eq)^2 ) dt
    double E = 0.0;   // error de temperatura acumulado  int |T - T_ref| dt  [K*s]

    for (int k = 0; k <= N; ++k)
    {
        const double power = res.u[k < N ? k : N - 1];   // en el ultimo instante se repite la ultima potencia
        file << k * dt << "," << res.X[k].x << "," << power << ","
             << res.lambda[k] << "," << J << "," << E << "\n";

        // Contribucion del intervalo [t_k, t_k+1] (regla del trapecio, u constante en el paso)
        if (k < N)
        {
            const double e0 = res.X[k].x - T_ref;
            const double e1 = res.X[k + 1].x - T_ref;
            const double du = res.u[k] - u_eq;
            J += dt * (0.25 * Q * (e0 * e0 + e1 * e1) + 0.5 * R * du * du);
            E += 0.5 * dt * (std::abs(e0) + std::abs(e1));
        }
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
        hist << i << "," << J << "," << res.errHist[i] << "," << res.tauHist[i] << "\n";

    std::cout << "Escritos results.csv y cost_history.csv" << std::endl;


        // Copiar el CSV al directorio de LaTeX (sobrescribe el anterior)
    const std::string destino =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\Figures\HeatTemperatureControl\results.csv)";

    std::ifstream src("results.csv", std::ios::binary);
    std::ofstream dst(destino, std::ios::binary);
    if (src && dst && dst << src.rdbuf()) {
        std::cout << "CSV copiado a " << destino << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino << std::endl;
    }

        const std::string destino2 =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\Figures\HeatTemperatureControl\cost_historyFBMtehod.csv)";

    std::ifstream src2("cost_history.csv", std::ios::binary);
    std::ofstream dst2(destino2, std::ios::binary);
    if (src2 && dst2 && dst2 << src2.rdbuf()) {
        std::cout << "CSV copiado a " << destino2 << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino2 << std::endl;
    }
    
    return 0;
}