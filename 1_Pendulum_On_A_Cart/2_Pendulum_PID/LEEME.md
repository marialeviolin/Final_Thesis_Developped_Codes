# PID del pendulo con ajuste manual

Copiar include/PIDManual.hpp a la carpeta include de tu proyecto LQR y src/main_pid_manual.cpp a src.
Usa lo que ya tienes: State.hpp, PendulumModel.hpp, Integrator.hpp, Matrix.hpp.

Compilar (desde la carpeta del proyecto):
    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main_pid_manual.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp -o PendulumPIDManual.exe
    .\PendulumPIDManual.exe

Ajuste: edita Kp, Ki, Kd en la ZONA DE AJUSTE de main_pid_manual.cpp, recompila y ejecuta.
Salida: results_pid.csv (t,x,x_dot,theta,theta_dot,force,J) y metricas por pantalla.

Referencia (phi0 = 0.1, 10 s): Kp=20, Ki=20, Kd=3 -> J = 0.3484, x(10) = -0.201 m, undershoot 24 %, Ts(2%) = 1.84 s.
Si Kp es muy bajo (por ejemplo 5) el pendulo se cae y el programa lo avisa.
