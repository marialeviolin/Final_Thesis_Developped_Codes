#include <iostream>
#include <fstream>
#include <cmath>
#include <string>

#include "State.hpp"
#include "PendulumModel.hpp"
#include "Integrator.hpp"
#include "Riccati.hpp"
#include "LinearModel.hpp"
#include "LQRController.hpp"
#include "Matrix.hpp"

namespace
{
// Coste instantaneo F = 1/2 (x^T Q x + R u^2)  (el mismo que usa el metodo Forward-Backward)
double runningCost(const Mat4& Q, double R, const State& s, double u)
{
    const Vec4 v = {s.x, s.x_dot, s.theta, s.theta_dot};
    double xQx = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            xQx += v[i] * Q[i][j] * v[j];
    return 0.5 * (xQx + R * u * u);
}
}  // namespace

int main()
{
    PendulumModel model;
    // Linealizamos y calculamos K
    const LinearModel lin=model.linearize();
    const Mat4 Q=identity();
    const double R=1.0;
    const Vec4 K=computeLQRGain(lin.A, lin.B,Q,R);
    std::cout<<"K=["<<K[0]<<", "<<K[1]<<", "<<K[2]<<", "<<K[3]<<"]"<<std::endl;
    LQRController controller(K[0],K[1],K[2],K[3]);

    State state;
    state.x = 0.0;
    state.x_dot = 0.0;
    state.theta = 0.01;
    state.theta_dot = 0.0;

    const double dt = 0.001; //pasodel tiempo
    const double t_final = 10.0;
    const int n_steps= static_cast<int>(std::round(t_final/dt));

    double J = 0.0;   // COSTE ACUMULADO: integral de F dt desde 0 hasta el instante t

    std::ofstream file("results.csv");
    if (!file.is_open()) {
        std::cerr << "ERROR: no se pudo abrir results.csv (¿esta abierto en Excel?)" << std::endl;
        return 1;
    }
    file << "t,x,x_dot,theta,theta_dot,force,J\n";

    std::cout << "F(0) = " << controller.computeForce(state) << std::endl;
    for (int i = 0; i <= n_steps; ++i)
    {
        const double t = i * dt;
        const double force = controller.computeForce(state);   // F = -K x, se recalcula en cada paso

        if (i % 10 == 0) {
            file << t << "," << state.x << "," << state.x_dot << ","
                 << state.theta << "," << state.theta_dot << "," << force << ","
                 << J << "\n";   // J = coste acumulado hasta t (antes de dar este paso)
        }

        if (i < n_steps)   // en t_final se escribe la ultima fila y no se avanza mas
        {
            const State next = rk4Step(model, state, force, dt);
            // trapecio en el estado; la fuerza es constante durante el paso
            J += dt * 0.5 * (runningCost(Q, R, state, force) + runningCost(Q, R, next, force));
            state = next;
        }
    }
    file.close();
    const std::string destino =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\FiguresPractical\PENDULUM\COST_0_01.csv)";

    std::ifstream src("results.csv", std::ios::binary);
    std::ofstream dst(destino, std::ios::binary);
    if (src && dst && dst << src.rdbuf()) {
        std::cout << "CSV copiado a " << destino << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino << std::endl;
    }
    // ... (aqui sigue tu bloque de copiar el CSV a LaTeX, sin cambios)

    std::cout << "Estado final: x=" << state.x << " theta=" << state.theta << std::endl;
    std::cout << "Coste acumulado final J = " << J << std::endl;
    return 0;
}