# 4_Pendulum_Gradient — pendulo invertido sobre un carro, metodo Forward-Backward (gradiente)

Todo el metodo usa **derivadas a mano** (Jacobianos del modelo en `PendulumModel.cpp`, derivadas del coste en
`CostFunction.cpp`). No hay diferencias finitas ni modelo linealizado en `src/` ni `include/`; solo se usan
diferencias finitas en `test/`, para comprobar las derivadas.

Estado X = [x, x_dot, phi, phi_dot]; u = F. Parametros: M=0.5, m=0.2, b=0.1, l=0.3, I=0.006, g=9.81.
El modelo es el de la forma canonica del informe (1.10), con x2 = theta = pi + phi.

## Metodo (ForwardBackwardSweep.cpp)
1. u inicial.  2. Dinamica hacia delante (RK4).  3. Adjunta hacia atras (RK4), lambda(T) = dPhi/dx(T).
4. Ecuacion de control: g = dH/du = dF/du + (df/du)^T lambda;  u* = u - g / (d2F/du2).
5. Converge si ||u* - u|| / ||u*|| < tolControl (o ||g|| < tolGradAbs).  6. Si no, u <- u - tau g (Armijo) y a 2.

## Ficheros
| fichero | contenido |
|---|---|
| PendulumModel | derivatives (f), jacobianX (df/dx), jacobianU (df/du) |
| CostFunction | F, dF/dx, dF/du, d2F/du2, Phi, dPhi/dx. `QuadraticCost(Q,R,Qf)`, `NonQuadraticCost(...)` |
| ForwardPass | forwardPass (estado), computeCost (J, regla del trapecio + Phi) |
| AdjointPass | adjointPass (lambda), controlGradient (g), solveControlEquation (u*) |
| ForwardBackwardSweep | el bucle del metodo |
| main.cpp | UN horizonte T (practico hasta ~1 s) -> results.csv, cost_history.csv |
| main_windows.cpp | horizonte deslizante, 120 s -> results_windows.csv, windows_history.csv |

## Compilar (desde la carpeta del proyecto)
Fuentes comunes: `src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/CostFunction.cpp src/ForwardBackwardSweep.cpp`

    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main.cpp <fuentes comunes> -o Pendulum.exe
    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main_windows.cpp <fuentes comunes> -o PendulumWindows.exe

Tests (los comandos estan en la cabecera de cada fichero):
    test/test_jacobian.cpp   derivadas del modelo a mano vs diferencias finitas
    test/test_cost.cpp       derivadas del coste, gradiente g vs dJ/du, lambda(T)

## Por que horizonte deslizante (main_windows.cpp)
Un unico problema de 120 s no converge con el metodo del gradiente (pendulo inestable, mal condicionado).
Cada paso: se parte del estado actual, se resuelve un horizonte Th = 0.5 s, se aplican solo los primeros
Tw = 0.1 s y el estado final es el inicial del siguiente. Con Th = Tw = 0.1 s el pendulo cae (probado, con
Qf = 0 y con varios Qf diagonales a mano, entre 0.7 y 3.2 s). Coste terminal usado: Qf = Q.

## Resultados de referencia
main.cpp (phi0 = 0.1, dt = 0.005, T = 1, Q = I, R = 1, Qf = 0): 5635 iteraciones, J = 0.14710766,
u(0) = -1.6756298 N, x(T) = -0.24678764 m, phi(T) = 0.018098692 rad.

main_windows.cpp (120 s, Th = 0.5, Tw = 0.1, Qf = I): 1200 ventanas, todas convergen, ~321 iteraciones por
ventana, ~37 s de calculo. max|phi| = 0.1, max|F| = 1.68 N, estado final x = -3.6e-6 m, phi = 3.4e-9 rad
(x tiende a 0 de forma exponencial lenta: -0.136 m a 10 s, -0.0020 m a 50 s).
