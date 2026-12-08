#pragma once

#include <string>
#include <vector>

#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

// Parametros del metodo
struct SweepOptions
{
    double tau0 = 1.0e-3;       // paso inicial tau de la actualizacion  u <- u - tau * g
    bool lineSearch = true;     // true: tau se ajusta solo (hasta que J baje); false: tau fijo
    double tauMin = 1.0e-15;    // si el paso necesario es menor, se da por estancado el metodo
    double armijo = 1.0e-4;     // J debe bajar al menos  armijo * tau * ||g||^2
    int maxIter = 20000;        // maximo de iteraciones
    double tolControl = 1.0e-3; // convergencia:  ||u* - u|| / ||u*|| < tolControl
    bool verbose = true;        // imprimir el progreso
    int printEvery = 500;       // cada cuantas iteraciones
};

// Resultado del metodo
struct SweepResult
{
    std::vector<double> u;       // control final (N valores; u[k] constante en el paso k)
    std::vector<State> X;        // estado final (N+1 valores)
    std::vector<Vec4> lambda;    // multiplicador de Lagrange final (N+1 valores)
    double J = 0.0;              // coste final
    double errU = 0.0;           // ||u* - u|| / ||u*|| final
    int iterations = 0;          // actualizaciones del control realizadas
    bool converged = false;      // se cumplio el criterio de convergencia del control?
    std::string reason;          // motivo de parada
    std::vector<double> Jhist;   // historia del coste
    std::vector<double> errHist; // historia del error del control
    std::vector<double> tauHist; // historia del paso tau
};

// Metodo Forward-Backward (barrido adelante-atras) con ecuaciones DINAMICA, ADJUNTA y de CONTROL.
//
//   PASO 1  Estimacion inicial del control u(t)                      (argumento u0)
//   PASO 2  Ecuacion DINAMICA hacia delante (RK4):  x_dot = f(x,u),  x(0) = x0.  Se guarda x(t).
//   PASO 3  Ecuacion ADJUNTA hacia atras (RK4):
//               lambda_dot = -dF/dx - (df/dx)^T lambda ,   lambda(T) = Qf x(T)
//   PASO 4  Ecuacion de CONTROL:  g = dH/du = R u + (df/du)^T lambda
//           El control que anula g es  u* = -R^-1 (df/du)^T lambda = u - g/R.
//   PASO 5  Convergencia: se compara u* con la estimacion u.  Si ||u* - u|| / ||u*|| < tolControl, fin.
//   PASO 6  Actualizacion  u <- u - tau * g   y se vuelve al PASO 2.
//
// Equivalencia con el metodo clasico "u <- (1-w) u + w u*" (relajacion w):
// como u* = u - g/R, queda  u - (w/R) g,  es decir, el mismo paso con  tau = w / R.
// Aqui tau se puede ajustar solo (lineSearch = true), que es lo que hace funcionar el metodo
// con el pendulo (planta inestable en lazo abierto).
//
// u0 tiene N valores (N pasos de tiempo dt, horizonte T = N dt).
SweepResult forwardBackwardSweep(const PendulumModel& model, const State& x0,
                                 const Mat4& Q, double R, const Mat4& Qf,
                                 double dt, const std::vector<double>& u0,
                                 const SweepOptions& opt);
