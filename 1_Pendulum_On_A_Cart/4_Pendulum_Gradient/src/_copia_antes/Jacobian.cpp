#include "Jacobian.hpp"

Vec4 toVec(const State& s)
{
    return {s.x, s.x_dot, s.theta, s.theta_dot};
}

State toState(const Vec4& v)
{
    State s;
    s.x = v[0];
    s.x_dot = v[1];
    s.theta = v[2];
    s.theta_dot = v[3];
    return s;
}

// Version analitica: las formulas estan en PendulumModel.cpp (tabla de la memoria)
Mat4 jacobianX(const PendulumModel& model, const State& x, double u)
{
    return model.jacobianX(x, u);
}

Vec4 jacobianU(const PendulumModel& model, const State& x, double u)
{
    return model.jacobianU(x, u);
}

// Version numerica: derivada centrada  [f(x + eps) - f(x - eps)] / (2 eps)
Mat4 jacobianXNumeric(const PendulumModel& model, const State& x, double u)
{
    const double eps = 1.0e-6;
    const Vec4 x0 = toVec(x);

    Mat4 A = zeros();
    for (int j = 0; j < 4; ++j)
    {
        Vec4 xp = x0;
        Vec4 xm = x0;
        xp[j] += eps;   // se mueve SOLO la componente j
        xm[j] -= eps;

        const Vec4 fp = toVec(model.derivatives(toState(xp), u));
        const Vec4 fm = toVec(model.derivatives(toState(xm), u));

        for (int i = 0; i < 4; ++i)
            A[i][j] = (fp[i] - fm[i]) / (2.0 * eps);   // columna j = derivadas respecto a x_j
    }
    return A;
}

Vec4 jacobianUNumeric(const PendulumModel& model, const State& x, double u)
{
    const double eps = 1.0e-6;
    const Vec4 fp = toVec(model.derivatives(x, u + eps));
    const Vec4 fm = toVec(model.derivatives(x, u - eps));

    Vec4 B;
    for (int i = 0; i < 4; ++i)
        B[i] = (fp[i] - fm[i]) / (2.0 * eps);
    return B;
}
