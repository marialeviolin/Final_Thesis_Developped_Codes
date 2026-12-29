#pragma once

#include "LinearModel.hpp"
#include "Matrix.hpp"

// Solucion estacionaria P de la ecuacion algebraica de Riccati del modelo LINEALIZADO:
//     A^T P + P A - P B R^-1 B^T P + Q = 0
// Se obtiene integrando con RK4 la Riccati diferencial hacia atras en el tiempo (desde P = 0)
// hasta que deja de cambiar. 1/2 x^T P x es el coste de llevar x a 0 con horizonte infinito
// (por eso sirve de coste terminal Qf en tramos cortos), y la ganancia LQR es K = R^-1 B^T P.
Mat4 steadyStateRiccati(const LinearModel& lin, const Mat4& Q, double R);

// Residuo de la ecuacion algebraica: max |A^T P + P A - P B R^-1 B^T P + Q| (para verificar)
double riccatiResidual(const LinearModel& lin, const Mat4& Q, double R, const Mat4& P);
