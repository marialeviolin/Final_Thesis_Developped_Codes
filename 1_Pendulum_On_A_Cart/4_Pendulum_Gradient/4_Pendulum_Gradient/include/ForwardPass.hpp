#pragma once
#include <vector>
#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

// PASO 1 (ecuacion DINAMICA): dado u(t), integra x' = f(x,u) con RK4.
// u tiene N valores (u[k] se mantiene constante en el paso k).
// Devuelve X con N+1 estados (X[0] = x0, X[N] = estado final).
std::vector<State> forwardPass(const PendulumModel& model, const State& x0,
                               const std::vector<double>& u, double dt);

// Coste J = dt * sum_k 1/2 (x'Qx + R u^2) + 1/2 x(T)' Qf x(T)
double computeCost(const std::vector<State>& X, const std::vector<double>& u,
                   const Mat4& Q, double R, const Mat4& Qf, double dt);
