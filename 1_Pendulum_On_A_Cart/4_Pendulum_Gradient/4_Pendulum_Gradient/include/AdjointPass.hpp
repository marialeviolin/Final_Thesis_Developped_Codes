#pragma once
#include <vector>
#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

// PASO 2 (ecuacion ADJUNTA): integra hacia atras, con RK4,
//     lambda' = -Q x - (df/dx)^T lambda ,   lambda(T) = Qf x(T)
// Devuelve lambda con N+1 vectores (lambda[N] = condicion final).
std::vector<Vec4> adjointPass(const PendulumModel& model, const std::vector<State>& X,
                              const std::vector<double>& u, const Mat4& Q,
                              const Mat4& Qf, double dt);

// PASO 3 (ecuacion de CONTROL): gradiente del coste respecto a u
//     g(t) = R u + (df/du)^T lambda
std::vector<double> controlGradient(const PendulumModel& model, const std::vector<State>& X,
                                    const std::vector<Vec4>& lambda,
                                    const std::vector<double>& u, double R);
