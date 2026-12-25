#pragma once

#include "Matrix.hpp"
#include "State.hpp"

// FUNCIONAL DE COSTE:   J = integral_0^T F(x,u) dt + Phi(x(T))
//
// Todo lo que depende de la eleccion del coste esta AQUI y solo aqui. Todas las derivadas se dan A MANO:
//   dFdx   = dF/dx        (vector de 4)       -> entra en la ecuacion adjunta
//   dFdu   = dF/du        (escalar)           -> entra en el gradiente g = dH/du
//   dFduu  = d2F/du2      (escalar, > 0)      -> paso de Newton para u* y criterio de convergencia
//   dPhidx = dPhi/dx(T)   (vector de 4)       -> condicion final de la adjunta, lambda(T)
class CostFunction
{
public:
    virtual ~CostFunction() = default;

    virtual double F(const State& x, double u) const = 0;
    virtual Vec4 dFdx(const State& x, double u) const = 0;
    virtual double dFdu(const State& x, double u) const = 0;
    virtual double dFduu(const State& x, double u) const = 0;

    virtual double Phi(const State& xT) const = 0;
    virtual Vec4 dPhidx(const State& xT) const = 0;
};

// Coste CUADRATICO:  F = 1/2 (x^T Q x + R u^2),   Phi = 1/2 x(T)^T Qf x(T)
class QuadraticCost : public CostFunction
{
public:
    QuadraticCost(const Mat4& Q, double R, const Mat4& Qf);

    double F(const State& x, double u) const override;
    Vec4 dFdx(const State& x, double u) const override;
    double dFdu(const State& x, double u) const override;
    double dFduu(const State& x, double u) const override;
    double Phi(const State& xT) const override;
    Vec4 dPhidx(const State& xT) const override;

private:
    Mat4 Q_;
    double R_;
    Mat4 Qf_;
};

// Coste NO cuadratico (ejemplo):
//   F   = 1/2 (q0 x^2 + q1 xdot^2 + q3 phidot^2) + q2 (1 - cos phi) + 1/2 R u^2 + 1/4 r4 u^4
//   Phi = 1/2 (f0 x^2 + f1 xdot^2 + f3 phidot^2) + f2 (1 - cos phi)
// (1 - cos phi) ~ phi^2/2 para phi pequeno, pero penaliza de forma acotada los angulos grandes.
class NonQuadraticCost : public CostFunction
{
public:
    NonQuadraticCost(double q0 = 1.0, double q1 = 1.0, double q2 = 1.0, double q3 = 1.0,
                     double R = 1.0, double r4 = 1.0,
                     double f0 = 0.0, double f1 = 0.0, double f2 = 0.0, double f3 = 0.0);

    double F(const State& x, double u) const override;
    Vec4 dFdx(const State& x, double u) const override;
    double dFdu(const State& x, double u) const override;
    double dFduu(const State& x, double u) const override;
    double Phi(const State& xT) const override;
    Vec4 dPhidx(const State& xT) const override;

private:
    double q0_, q1_, q2_, q3_, R_, r4_;
    double f0_, f1_, f2_, f3_;
};
