# 4_Pendulum_Gradient (version limpia: sin Jacobian.*, sin LinearModel.hpp)

Compilar desde esta carpeta:

Un solo horizonte (main.cpp tiene T = 100 s: pon T = 1.0 para que converja):
    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/ForwardBackwardSweep.cpp -o Pendulum.exe

Horizonte deslizante, 120 s (1200 ventanas de 0.1 s sobre un horizonte de 0.5 s):
    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main_windows.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/ForwardBackwardSweep.cpp -o PendulumWindows.exe

Resultados de referencia: T = 1 s -> 5635 iteraciones, J = 0.14710766.
120 s por ventanas: todas convergen, estado final x = -3.6e-6 m, phi = 3.4e-9 rad (unos 37 s de calculo).
