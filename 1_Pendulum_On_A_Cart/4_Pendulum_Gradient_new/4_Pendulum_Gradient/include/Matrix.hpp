#pragma once

#include <array>

// Vector de 4 componentes y matriz 4x4
using Vec4 = std::array<double, 4>;
using Mat4 = std::array<std::array<double, 4>, 4>;

Mat4 zeros();                                   // matriz de ceros
Mat4 identity();                                // matriz identidad
Mat4 transpose(const Mat4& a);                  // a^T
Mat4 multiply(const Mat4& a, const Mat4& b);    // a * b
Vec4 multiply(const Mat4& a, const Vec4& v);    // a * v
Mat4 outer(const Vec4& u, const Vec4& v);       // u * v^T
Mat4 add(const Mat4& a, const Mat4& b);         // a + b
Mat4 scale(double k, const Mat4& a);            // k * a
