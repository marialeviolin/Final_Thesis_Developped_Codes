// PID sobre el angulo del pendulo, con AJUSTE MANUAL de las ganancias.
// La planta que se simula es el modelo NO lineal completo (RK4).
//
// Como ajustar (prueba y error):
//   1) Pon Ki = 0 y Kd = 0 y sube Kp.   (Si Kp es muy bajo, el pendulo se cae.)
//   2) Anade Kd hasta que las oscilaciones se amortigüen.
//   3) Anade Ki poco a poco.
// Cambia las ganancias en la ZONA DE AJUSTE, recompila y mira las metricas que imprime al final.

#include <cmath>
#include <fstream>
#include <iostream>
#include <filesystem>

#include "State.hpp"
#include "PendulumModel.hpp"
#include "Integrator.hpp"
#include "Matrix.hpp"
#include "PIDManual.hpp"

namespace
{
// Coste instantaneo F = 1/2 (x^T Q x + R u^2)  (el mismo que en el LQR), solo para comparar ajustes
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
    // ===================== ZONA DE AJUSTE =====================
    const double Kp = 20.0;      // ganancia proporcional   [N/rad]
    const double Ki = 20.0;      // ganancia integral       [N/(rad s)]
    const double Kd = 3.0;       // ganancia derivativa     [N s/rad]

    const double phi0    = 0.01;  // angulo inicial [rad]
    const double t_final = 10.0; // duracion [s]
    const double dt      = 0.001;// paso de tiempo [s]
    // ==========================================================

    PendulumModel model;
    PIDController controller(Kp, Ki, Kd);   // referencia phi_ref = 0 (vertical)

    const Mat4 Q = identity();   // solo para el coste J
    const double R = 1.0;

    State state;
    state.x = 0.0;
    state.x_dot = 0.0;
    state.theta = phi0;
    state.theta_dot = 0.0;

    const int n_steps = static_cast<int>(std::round(t_final / dt));

    double J = 0.0;               // coste acumulado
    double phi_min = phi0;        // si baja de 0 hay "undershoot" (el pendulo pasa al otro lado)
    double t_asent = 0.0;         // ultimo instante con |phi| > 2 % de phi0
    double F_max = 0.0;           // maxima fuerza en valor absoluto
    bool caido = false;

    std::ofstream file("results_pid.csv");
    if (!file.is_open()) {
        std::cerr << "ERROR: no se pudo abrir results_pid.csv (¿esta abierto en Excel?)" << std::endl;
        return 1;
    }
    file << "t,x,x_dot,theta,theta_dot,force,J\n";

    for (int i = 0; i <= n_steps; ++i)
    {
        const double t = i * dt;

        // 1) El controlador mide phi y phi_dot y calcula la fuerza (UNA vez por paso)
        const double force = controller.update(state.theta, state.theta_dot, dt);

        // metricas
        F_max   = std::fmax(F_max, std::fabs(force));
        phi_min = std::fmin(phi_min, state.theta);
        if (std::fabs(state.theta) > 0.02 * std::fabs(phi0)) t_asent = t;

        if (i % 10 == 0) {
            file << t << "," << state.x << "," << state.x_dot << ","
                 << state.theta << "," << state.theta_dot << "," << force << ","
                 << J << "\n";
        }

        if (i < n_steps)
        {
            // 2) La planta avanza un paso con esa fuerza CONSTANTE (RK4 sobre el modelo no lineal)
            const State next = rk4Step(model, state, force, dt);
            J += dt * 0.5 * (runningCost(Q, R, state, force) + runningCost(Q, R, next, force));
            state = next;

            // 3) Si el pendulo se ha caido (mas de ~86 grados), parar
            if (!std::isfinite(state.theta) || std::fabs(state.theta) > 1.5) {
                caido = true;
                std::cout << "El pendulo se ha CAIDO en t = " << t + dt << " s (|phi| > 1.5 rad)." << std::endl;
                break;
            }
        }
    }
    file.close();



    std::cout << "Ganancias: Kp=" << Kp << "  Ki=" << Ki << "  Kd=" << Kd << std::endl;
    if (!caido) {
        std::cout << "Estado final:  x=" << state.x << " m   phi=" << state.theta << " rad" << std::endl;
        std::cout << "Coste acumulado J = " << J << std::endl;
        std::cout << "max|F| = " << F_max << " N   undershoot = "
                  << -100.0 * std::fmin(phi_min, 0.0) / phi0 << " %   t_asentamiento(2%) = ";
        if (t_asent > t_final - 2.0 * dt) std::cout << "no se asienta en " << t_final << " s" << std::endl;
        else                              std::cout << t_asent << " s" << std::endl;
    }

    namespace fs = std::filesystem;
    const fs::path destino =
        R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\FiguresPractical\PENDULUM\PID_0_01.csv)";

    std::error_code ec;
    fs::create_directories(destino.parent_path(), ec);   // crea la carpeta si no existe
    if (ec) std::cerr << "No se pudo crear la carpeta: " << ec.message() << std::endl;

    fs::copy_file("results_pid.csv", destino, fs::copy_options::overwrite_existing, ec);
    if (ec) std::cerr << "ERROR copiando el CSV: " << ec.message() << std::endl;
    else    std::cout << "CSV copiado a " << destino.string() << std::endl;
    return 0;
}
