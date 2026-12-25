#pragma once

#include "State.hpp"
#include "Matrix.hpp"

// Pendulo invertido sobre un carro (modelo NO lineal).
class PendulumModel
{
public:
    PendulumModel();

    State derivatives(const State& state, double force) const;
    Mat4 jacobianX(const State& state, double force) const;
    Vec4 jacobianU(const State& state, double force) const;

private:
    double M, m, b, l, I, g;   // parametros fisicos
};
