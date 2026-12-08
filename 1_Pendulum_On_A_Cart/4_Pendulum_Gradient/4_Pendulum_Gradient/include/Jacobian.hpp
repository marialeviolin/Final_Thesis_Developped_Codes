#pragma once

#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

// Conversion State <-> Vec4 (para poder usar las funciones de Matrix.hpp)
Vec4 toVec(const State& s);
State toState(const Vec4& v);

// Jacobianos DERIVADOS A MANO de f(x,u) (los que usa el metodo):
//   A(x,u) = df/dx   (4x4)       B(x,u) = df/du   (4x1)
// Evaluados en el estado x y la fuerza u de cada instante de la trayectoria.
Mat4 jacobianX(const PendulumModel& model, const State& x, double u);
Vec4 jacobianU(const PendulumModel& model, const State& x, double u);

// Version NUMERICA (diferencias finitas centradas sobre model.derivatives).
// Solo sirve para VERIFICAR las expresiones analiticas (ver test/test_jacobian.cpp).
Mat4 jacobianXNumeric(const PendulumModel& model, const State& x, double u);
Vec4 jacobianUNumeric(const PendulumModel& model, const State& x, double u);
