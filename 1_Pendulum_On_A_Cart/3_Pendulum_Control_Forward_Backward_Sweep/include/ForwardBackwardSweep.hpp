#pragma once

#include <string>
#include <vector>

#include "CostFunction.hpp"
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
    double tolGradAbs = 1.0e-10; // tambien se da por convergido si ||g|| < tolGradAbs (control ya optimo en
                                 // valor absoluto; evita iterar con ruido cuando el estado es ~0, p. ej. en
                                 // ventanas sucesivas)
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
    double gradNorm = 0.0;       // ||g|| final (norma L2 en el tiempo del gradiente)
    int iterations = 0;          // actualizaciones del control realizadas
    bool converged = false;      // se cumplio el criterio de convergencia del control?
    std::string reason;          // motivo de parada
    std::vector<double> Jhist;   // historia del coste
    std::vector<double> errHist; // historia del error del control
    std::vector<double> tauHist; // historia del paso tau
};

// Metodo Forward-Backward (barrido adelante-atras): pasos 1 a 6 (ver ForwardBackwardSweep.cpp).
SweepResult forwardBackwardSweep(const PendulumModel& model, const State& x0,
                                 const CostFunction& cost, double dt,
                                 const std::vector<double>& u0, const SweepOptions& opt);
