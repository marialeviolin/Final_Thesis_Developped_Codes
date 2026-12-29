# Simulacion de 120 s con ventanas de 0.1 s

Por que el programa original no pasa de ~1 s: el metodo Forward-Backward (gradiente) resuelve UN solo problema de
control optimo en todo el horizonte. Con un pendulo inestable, cuanto mas largo es T peor condicionado esta el
problema: converge para T ~ 1 s, es muy lento a partir de 1.5 s y no avanza a 100 s. La solucion es resolver
tramos cortos (0.1 s) encadenados: el estado final de cada ventana es el inicial de la siguiente.

## Ficheros (copiar a las carpetas de tu proyecto)
- include/Riccati.hpp, src/Riccati.cpp      NUEVOS: Riccati estacionaria P del modelo linealizado.
- src/main_windows.cpp                       NUEVO: encadena 1200 ventanas de 0.1 s (= 120 s).
- test/test_riccati.cpp                      NUEVO: comprueba P.
- include/ForwardBackwardSweep.hpp, src/ForwardBackwardSweep.cpp
    PARCHE pequeno (si ya tienes tu copia modificada, aplica solo estas lineas, ver abajo).

## Parche en tu ForwardBackwardSweep
En SweepOptions (.hpp), junto a tolControl:
    double tolGradAbs = 1.0e-10;   // tambien convergido si ||g|| < tolGradAbs

En el .cpp, donde se calcula si converge (sustituye la condicion que usas ahora):
    const bool smallGrad = gNorm < opt.tolGradAbs;
    const bool convergedNow = err < opt.tolControl || smallGrad;
y en el motivo de parada:
    res.reason = smallGrad ? "gradiente practicamente nulo (||g|| < tolGradAbs)"
                           : "el control converge (||u* - u|| / ||u*|| < tolControl)";

## Compilar y ejecutar (desde la carpeta del proyecto)
    g++ -std=c++17 -O2 -Wall -Wextra -Iinclude src/main_windows.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/Jacobian.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/CostFunction.cpp src/Riccati.cpp src/ForwardBackwardSweep.cpp -o PendulumWindows.exe
    .\PendulumWindows.exe
(si has quitado Jacobian.cpp, quitalo tambien de la lista)

Test de Riccati:
    g++ -std=c++17 -Wall -Wextra -Iinclude test/test_riccati.cpp src/PendulumModel.cpp src/Matrix.cpp src/Riccati.cpp -o TestRiccati.exe

Salidas: results_windows.csv (t,x,xdot,phi,phidot,F; 24001 filas; en pgfplots usa `each nth point=20`) y
windows_history.csv (window,iterations,J,converged).

## Resultados de referencia (phi0 = 0.1, dt = 0.005, Q = I, R = 1, Qf = P)
- 1200 ventanas, todas convergen; ~4 iteraciones por ventana (maximo 16); unos 0.2 s de calculo.
- Estado final a 120 s: x ~ 4e-11 m, phi ~ 1e-11 rad. max|phi| = 0.1.
- Frente al LQR en lazo cerrado: max|dphi| = 1.05e-3 rad, max|du| = 0.035 N (fuerza maxima del LQR 2.04 N).
  Esa diferencia es de discretizacion (baja ~1/2 al dividir dt por 2) y proporcional a phi0; NO depende de tolControl.

## Importante
- Qf = P es necesario. Con Qf = 0 cada ventana solo "mira" 0.1 s y el pendulo cae (phi -> pi).
- Para cambiar el tiempo total: Ttotal en main_windows.cpp (debe ser multiplo de Tw).
