// Forward-Backward con HORIZONTE DESLIZANTE para tiempos largos (p. ej. 120 s), sin linealizar nada.
//
// Un unico problema de 120 s no se puede resolver con el metodo del gradiente (el pendulo es inestable y
// el problema esta muy mal condicionado). Se resuelven muchos problemas cortos encadenados:
//
//   en cada paso:  1) se parte del estado actual x(t)
//                  2) se resuelve el problema optimo no lineal en un horizonte Th (Forward-Backward)
//                  3) se aplican solo los primeros Tw = 0.1 s de la fuerza obtenida
//                  4) el estado alcanzado es el inicial del paso siguiente
//
// Si Th = Tw (ventanas de 0.1 s sin mas), el pendulo cae: cada problema solo mira 0.1 s hacia delante.
// Por eso se resuelve un horizonte mas largo (Th = 0.5 s) y de el solo se aplica el primer tramo.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "ForwardBackwardSweep.hpp"
#include "ForwardPass.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

int main()
{
    // ---------- 1. Datos del problema ----------
    PendulumModel model;

    const double dt = 0.005;       // paso de tiempo [s]
    const double Tw = 0.1;         // tramo que se APLICA en cada paso [s]
    const double Th = 0.5;         // horizonte que se RESUELVE en cada paso [s]  (Th >= Tw)
    const double Ttotal = 120.0;   // tiempo total [s] (multiplo de Tw)

    const int Na = static_cast<int>(std::round(Tw / dt));          // pasos aplicados por ventana
    const int N = static_cast<int>(std::round(Th / dt));           // pasos del horizonte
    const int W = static_cast<int>(std::round(Ttotal / Tw));       // numero de ventanas

    State x0;
    x0.x = 0.0;
    x0.x_dot = 0.0;
    x0.theta=0.01;
    x0.theta_dot = 0.0;

    // ---------- 2. Coste (el mismo en todas las ventanas): F = 1/2 (x^T Q x + R u^2), Phi = 1/2 x(T)^T Qf x(T) ----------
    Mat4 Q = identity();
    Q[2][2] =10.0; 
    const double R = 1.0;
    const Mat4 Qf = Q;    // coste terminal. Con Qf = 0 y Th = 0.5 s tambien se sostiene, pero x deriva mas

    // ---------- 3. Parametros del metodo (en cada ventana) ----------
    SweepOptions opt;
    opt.tau0 = 1.0e-3;
    opt.lineSearch = true;
    opt.maxIter = 20000;
    opt.tolControl = 1.0e-3;
    opt.verbose = false;
    double Jacc = 0.0;  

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
    file << "t,x,xdot,phi,phidot,F,J\n";
    hist << "window,iterations,J,converged\n";

    State x = x0;
    std::vector<double> u(N, 0.0);   // estimacion inicial de la primera ventana: u = 0
    int notConverged = 0;
    long totalIter = 0;
    int maxIter = 0;
    double maxPhi = 0.0;
    double maxForce = 0.0;

    for (int w = 0; w < W; ++w)
    {
        // Resolver el problema de horizonte Th partiendo del estado actual
        const SweepResult res = forwardBackwardSweep(model, x, Q, R, Qf, dt, u, opt);

        if (!res.converged)
            ++notConverged;
        totalIter += res.iterations;
        maxIter = std::max(maxIter, res.iterations);
    const std::vector<State> Xa(res.X.begin(), res.X.begin() + Na + 1);   // Na+1 estados
    const std::vector<double> ua(res.u.begin(), res.u.begin() + Na);      // Na fuerzas
    const std::vector<double> Jw = accumulatedCost(Xa, ua, Q, R, dt);     // Jw[0]=0 ... Jw[Na]

        // Aplicar solo los primeros Na pasos: se guardan y el estado avanza
        for (int k = 0; k < Na; ++k)
        {
        file << w * Tw + k * dt << "," << res.X[k].x << "," << res.X[k].x_dot << ","
             << res.X[k].theta << "," << res.X[k].theta_dot << "," << res.u[k] << ","
             << Jacc + Jw[k] << "\n";   
            maxPhi = std::max(maxPhi, std::fabs(res.X[k].theta));
            maxForce = std::max(maxForce, std::fabs(res.u[k]));
        }
        hist << w << "," << res.iterations << "," << res.J << "," << (res.converged ? 1 : 0) << "\n";
    Jacc += Jw[Na];    
        x = res.X[Na];     // estado al final de los Na pasos aplicados

        // Estimacion inicial de la ventana siguiente: control desplazado Na pasos (el final se repite)
        std::vector<double> next(N);
        for (int k = 0; k < N; ++k)
            next[k] = (k + Na < N) ? res.u[k + Na] : res.u[N - 1];
        u = next;

        if (!std::isfinite(x.theta) || std::fabs(x.theta) > 1.5)
        {
            std::cerr << "ERROR: el pendulo cae (phi = " << x.theta << " rad) en t = " << (w + 1) * Tw << " s" << std::endl;
            return 1;
        }
        if (w % 100 == 0 || w == W - 1)
            std::cout << "ventana " << std::setw(4) << w << "  t = " << std::setw(6) << (w + 1) * Tw
                      << " s  phi = " << std::setw(12) << x.theta << "  x = " << std::setw(12) << x.x
                      << "  iteraciones = " << res.iterations << std::endl;
    }
    file << W * Tw << "," << x.x << "," << x.x_dot << "," << x.theta << "," << x.theta_dot << ",0\n";

    std::cout << std::setprecision(6);
    std::cout << "\nVentanas: " << W << " (aplicando " << Tw << " s de un horizonte de " << Th << " s); sin converger: "
              << notConverged << "\n";
    std::cout << "Iteraciones por ventana: media " << static_cast<double>(totalIter) / W << ", maxima " << maxIter << "\n";
    std::cout << "Estado final (t = " << Ttotal << " s): x = " << x.x << " m, phi = " << x.theta << " rad\n";
    std::cout << "max |phi| = " << maxPhi << " rad, max |F| = " << maxForce << " N\n";
    std::cout << "Escritos results_windows.csv y windows_history.csv" << std::endl;

    const std::string destino =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\FiguresPractical\PENDULUM\State_History_00_1.csv)";

    std::ifstream src("results_windows.csv", std::ios::binary);
    std::ofstream dst(destino, std::ios::binary);
    if (src && dst && dst << src.rdbuf()) {
        std::cout << "CSV copiado a " << destino << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino << std::endl;
    }

        const std::string destino2 =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\FiguresPractical\PENDULUM\cost_History_0_01.csv)";

    std::ifstream src2("windows_history.csv", std::ios::binary);
    std::ofstream dst2(destino2, std::ios::binary);
    if (src2 && dst2 && dst2 << src2.rdbuf()) {
        std::cout << "CSV copiado a " << destino2 << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino2 << std::endl;
    }


    return 0;
}
