#pragma once
#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

// Conversion State <-> Vec4 (para poder usar las funciones de Matrix.hpp)
Vec4  toVec(const State& s);
State toState(const Vec4& v);

// Jacobianos de f(x,u) calculados numericamente (diferencias finitas centradas)
//   A(x,u) = df/dx   (matriz 4x4)
//   B(x,u) = df/du   (vector 4x1)
Mat4 jacobianX(const PendulumModel& model, const State& x, double u);
Vec4 jacobianU(const PendulumModel& model, const State& x, double u);
