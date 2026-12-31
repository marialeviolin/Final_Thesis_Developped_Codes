#pragma once

#include <vector>

#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

// Ecuacion DINAMICA (pasada hacia delante):
//     X_dot = f(X, u) ,   X(0) = x0
// Dado el control u (N valores, u[k] constante durante el paso k), integra con RK4.
// Devuelve X con N+1 estados: X[0] = x0, ..., X[N] = estado final.
std::vector<State> forwardPass(const PendulumModel& model, const State& x0,
                               const std::vector<double>& u, double dt);

// Coste  J = integral de F dt + Phi(x(T)),  con
//     F   = 1/2 (x^T Q x + R u^2)      (coste de funcionamiento)
//     Phi = 1/2 x(T)^T Qf x(T)         (coste terminal)
// La integral se calcula con la regla del TRAPECIO para el termino del estado
// (u es constante en cada paso, asi que su termino es exacto).
// Importante: la regla del trapecio hace que este coste sea coherente con el gradiente de la
// ecuacion adjunta continua; con una regla rectangular el gradiente tiene un error de orden dt
// y el metodo se estanca lejos del optimo.
double computeCost(const std::vector<State>& X, const std::vector<double>& u,
                   const Mat4& Q, double R, const Mat4& Qf, double dt);

std::vector<double> accumulatedCost(const std::vector<State>& X, const std::vector<double>& u,
                                    const Mat4& Q, double R, double dt);
