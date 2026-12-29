#pragma once

#include "Matrix.hpp"

// Modelo linealizado  X_dot = A X + B u   (alrededor de la vertical)
struct LinearModel
{
    Mat4 A;   // 4x4
    Vec4 B;   // 4x1
};
