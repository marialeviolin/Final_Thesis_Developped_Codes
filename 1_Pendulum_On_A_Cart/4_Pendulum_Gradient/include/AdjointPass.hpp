#pragma once

#include <vector>

#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

// Convenio (Lagrange):  H = F + lambda^T f ,  con  F = 1/2 (x^T Q x + R u^2).
// (En los apuntes el multiplicador puede estar definido con el signo contrario:
//  lambda_apuntes = -lambda; solo cambia el signo de los terminos con lambda.)

// Ecuacion ADJUNTA (pasada hacia atras), integrada con RK4 de t = T a t = 0:
//     lambda_dot = -dF/dx - (df/dx)^T lambda  =  -Q x - (df/dx)^T lambda
//     lambda(T)  =  dPhi/dx(T)                =  Qf x(T)
// dF/dx = Q x se DEFINE a mano a partir del coste elegido (no se resuelve numericamente);
// df/dx es el jacobiano derivado a mano de la dinamica.
// Devuelve lambda con N+1 vectores: lambda[N] es la condicion final.
std::vector<Vec4> adjointPass(const PendulumModel& model, const std::vector<State>& X,
                              const std::vector<double>& u, const Mat4& Q,
                              const Mat4& Qf, double dt);

// Ecuacion de CONTROL: gradiente del coste respecto al control,
//     g(t) = dH/du = dF/du + (df/du)^T lambda = R u + (df/du)^T lambda
// (N valores, uno por paso). El control que anula g es  u* = -R^-1 (df/du)^T lambda.
std::vector<double> controlGradient(const PendulumModel& model, const std::vector<State>& X,
                                    const std::vector<Vec4>& lambda,
                                    const std::vector<double>& u, double R);
