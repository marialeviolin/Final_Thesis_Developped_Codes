#pragma once

#include "State.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

// Conversion State <-> Vec4 (para poder usar las funciones de Matrix.hpp)
Vec4 toVec(const State& s);
State toState(const Vec4& v);
