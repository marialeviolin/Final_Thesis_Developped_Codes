#pragma once

#include "State.hpp"
#include "Matrix.hpp"
#include "LinearModel.hpp"

// Pendulo invertido sobre un carro (modelo NO lineal).
class PendulumModel
{
public:
    PendulumModel();

    // Ecuaciones de movimiento NO lineales: devuelve X_dot = f(X, F).
    State derivatives(const State& state, double force) const;

    // Linealizacion alrededor de la vertical (A y B constantes). Solo la usa el LQR.
    LinearModel linearize() const;

    // Jacobianos de f(X,u) derivados a mano (tabla de la memoria), evaluados en (state, force):
    //   jacobianX = df/dX   (matriz 4x4)
    //   jacobianU = df/du   (vector 4x1)
    // Se usan en la ecuacion adjunta y en la ecuacion de control.
    Mat4 jacobianX(const State& state, double force) const;
    Vec4 jacobianU(const State& state, double force) const;

private:
    double M, m, b, l, I, g;   // parametros fisicos
};
