# 4_Pendulum_Gradient — Metodo Forward-Backward (adjunta) para el pendulo invertido

Resuelve el problema de control optimo del pendulo sobre el carro con el modelo NO lineal,
iterando: dinamica hacia delante (RK4) -> adjunta hacia atras (RK4) -> ecuacion de control ->
actualizacion del control. Ver `include/ForwardBackwardSweep.hpp` para los pasos.

## Compilar y ejecutar (PowerShell, desde esta carpeta)

```
g++ -std=c++17 -Wall -Wextra -Iinclude src/main.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/Jacobian.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/ForwardBackwardSweep.cpp -o Pendulum.exe
.\Pendulum.exe
```

Test de los jacobianos derivados a mano (compara con diferencias finitas):

```
g++ -std=c++17 -Wall -Wextra -Iinclude test/test_jacobian.cpp src/PendulumModel.cpp src/Matrix.cpp src/Jacobian.cpp -o TestJacobian.exe
.\TestJacobian.exe
```

## Ficheros

| Fichero | Contenido |
|---|---|
| `State.hpp` | estado X = [x, x_dot, phi, phi_dot] y operadores + y * |
| `Matrix.hpp/.cpp` | matrices 4x4 y vectores de 4 componentes |
| `LinearModel.hpp` | A, B de la linealizacion (no se usa en este metodo) |
| `PendulumModel.hpp/.cpp` | dinamica no lineal `derivatives` y **jacobianos a mano** `jacobianX`, `jacobianU` (tabla de la memoria, constantes C1..C12) |
| `Integrator.hpp/.cpp` | un paso de RK4 |
| `Jacobian.hpp/.cpp` | acceso a los jacobianos + version numerica (solo para verificar) |
| `ForwardPass.hpp/.cpp` | ecuacion DINAMICA hacia delante y coste J (regla del trapecio) |
| `AdjointPass.hpp/.cpp` | ecuacion ADJUNTA hacia atras y ecuacion de CONTROL (gradiente) |
| `ForwardBackwardSweep.hpp/.cpp` | **la rutina completa** (pasos 1 a 6 en bucle) |
| `main.cpp` | datos del problema, llamada a la rutina y escritura de resultados |
| `test/test_jacobian.cpp` | verificacion de los jacobianos |

## Salidas

* `results.csv`: `t,x,xdot,phi,phidot,F,l0,l1,l2,l3` (estado, fuerza y multiplicador de Lagrange).
* `cost_history.csv`: `iter,J,errU,tau` (convergencia).

Ambos tienen punto decimal y cabeceras sin guion bajo, listos para `pgfplots`
(`table[x=t, y=phi, col sep=comma]{results.csv}`).

## Limitaciones conocidas

* Con el pendulo (inestable en lazo abierto) el metodo converge bien para horizontes del orden de
  1 s. Para horizontes mayores el descenso de gradiente es muy lento.
* Con `Qf = 0` el carro termina desplazado respecto al origen.
