#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>

#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "ForwardPass.hpp"
#include "AdjointPass.hpp"

int main()
{
    // ---------- 1. Datos del problema ----------
    PendulumModel model;

    const Mat4 Q = identity();          // penalizacion del estado
    const double R = 1.0;               // penalizacion del control
    const Mat4 Qf = zeros();            // coste terminal

    const double dt = 0.01;             // paso de tiempo (s)
    const double T = 1.0;               // horizonte (s)
    const int N = static_cast<int>(std::round(T / dt));

    State x0;                           // estado inicial
    x0.x = 0.0;
    x0.x_dot = 0.0;
    x0.theta = 0.1;
    x0.theta_dot = 0.0;

    // ---------- 2. Parametros del metodo de gradiente ----------
    const bool useLineSearch = true;    // true: tau se ajusta solo; false: tau fijo
    double tau = 1.0e-3;                // paso (si useLineSearch, es solo el valor inicial)
    const int maxIter = 5000;
    const double tol = 1.0e-6;          // criterio de parada: norma del gradiente

    // ---------- 3. Control inicial u_0(t) = 0 ----------
    std::vector<double> u(N, 0.0);

    std::ofstream hist("cost_history.csv");
    hist << "iter,J,grad_norm,tau\n";

    int iter = 0;
    for (; iter < maxIter; ++iter)
    {
        // PASO 1 - Ecuacion DINAMICA (forward, RK4): u -> x(t)
        const std::vector<State> X = forwardPass(model, x0, u, dt);
        const double J = computeCost(X, u, Q, R, Qf, dt);

        // PASO 2 - Ecuacion ADJUNTA (backward, RK4): x(t), u(t) -> lambda(t)
        const std::vector<Vec4> lambda = adjointPass(model, X, u, Q, Qf, dt);

        // PASO 3 - Ecuacion de CONTROL: gradiente g = dJ/du
        const std::vector<double> g = controlGradient(model, X, lambda, u, R);

        double g2 = 0.0;                                     // ||g||^2 = integral de g^2 dt
        for (double gi : g) g2 += gi * gi;
        g2 *= dt;

        hist << iter << "," << J << "," << std::sqrt(g2) << "," << tau << "\n";
        if (std::sqrt(g2) < tol) break;                      // convergido

        // PASO 4 - Actualizar el control: u_{n+1} = u_n - tau * g
        if (!useLineSearch)
        {
            for (int k = 0; k < N; ++k) u[k] -= tau * g[k];
        }
        else
        {
            // Se prueba un tau algo mayor que el anterior y se reduce a la mitad
            // hasta que el coste baje de verdad (condicion de Armijo).
            double a = 2.0 * tau;
            std::vector<double> uNew(N);
            while (true)
            {
                for (int k = 0; k < N; ++k) uNew[k] = u[k] - a * g[k];
                const std::vector<State> Xn = forwardPass(model, x0, uNew, dt);
                const double Jn = computeCost(Xn, uNew, Q, R, Qf, dt);
                if (std::isfinite(Jn) && Jn <= J - 1.0e-4 * a * g2) break;
                a *= 0.5;
                if (a < 1.0e-14) { std::cerr << "No se encuentra un paso valido." << std::endl; a = 0.0; break; }
            }
            if (a == 0.0) break;
            u = uNew;
            tau = a;
        }
        // PASO 5 - Volver al paso 1 (siguiente iteracion del bucle)
    }

    // ---------- 4. Resultado final: simulacion con el u optimo ----------
    const std::vector<State> X = forwardPass(model, x0, u, dt);
    const double J = computeCost(X, u, Q, R, Qf, dt);

    std::ofstream file("results.csv");
    if (!file.is_open()) {
        std::cerr << "ERROR: no se pudo abrir results.csv (esta abierto en otro programa?)" << std::endl;
        return 1;
    }
    file << "t,x,x_dot,theta,theta_dot,force\n";
    for (int k = 0; k <= N; ++k)
    {
        const double force = (k < N) ? u[k] : u[N - 1];
        file << k * dt << "," << X[k].x << "," << X[k].x_dot << ","
             << X[k].theta << "," << X[k].theta_dot << "," << force << "\n";
    }

    std::cout << "Iteraciones: " << iter << std::endl;
    std::cout << "Coste final J = " << J << std::endl;
    std::cout << "Estado final: x=" << X[N].x << " theta=" << X[N].theta << std::endl;
    return 0;
}
