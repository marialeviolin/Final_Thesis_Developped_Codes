// Comprueba las derivadas a mano jacobianX y jacobianU del modelo contra diferencias finitas.
// (Las diferencias finitas SOLO se usan aqui, como verificacion; el metodo no las usa.)
//
// Compilar desde la carpeta del proyecto:
//   g++ -std=c++17 -Wall -Wextra -Iinclude test/test_jacobian.cpp src/PendulumModel.cpp src/Matrix.cpp -o TestJacobian.exe
#include <cmath>
#include <cstdlib>
#include <iostream>

#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

namespace
{
// Jacobiano numerico (derivadas centradas) de f respecto a x = [x, x_dot, phi, phi_dot]
Mat4 numericJacobianX(const PendulumModel& model, const State& s, double u)
{
    Mat4 A = zeros();
    const double h = 1.0e-6;
    for (int j = 0; j < 4; ++j)
    {
        Vec4 vp = toVec(s), vm = toVec(s);
        vp[j] += h;
        vm[j] -= h;
        const Vec4 fp = toVec(model.derivatives(toState(vp), u));
        const Vec4 fm = toVec(model.derivatives(toState(vm), u));
        for (int i = 0; i < 4; ++i)
            A[i][j] = (fp[i] - fm[i]) / (2.0 * h);
    }
    return A;
}

Vec4 numericJacobianU(const PendulumModel& model, const State& s, double u)
{
    const double h = 1.0e-6;
    const Vec4 fp = toVec(model.derivatives(s, u + h));
    const Vec4 fm = toVec(model.derivatives(s, u - h));
    Vec4 B;
    for (int i = 0; i < 4; ++i)
        B[i] = (fp[i] - fm[i]) / (2.0 * h);
    return B;
}

double rnd(double a, double b)
{
    return a + (b - a) * (static_cast<double>(std::rand()) / RAND_MAX);
}
}  // namespace

int main()
{
    const PendulumModel model;
    std::srand(1);

    double worstA = 0.0, worstB = 0.0;
    for (int n = 0; n < 5000; ++n)
    {
        State s;
        s.x = rnd(-1, 1);
        s.x_dot = rnd(-2, 2);
        s.theta = rnd(-1.0, 1.0);
        s.theta_dot = rnd(-3, 3);
        const double u = rnd(-5, 5);

        const Mat4 A = model.jacobianX(s, u), An = numericJacobianX(model, s, u);
        const Vec4 B = model.jacobianU(s, u), Bn = numericJacobianU(model, s, u);
        for (int i = 0; i < 4; ++i)
        {
            worstB = std::fmax(worstB, std::fabs(B[i] - Bn[i]) / (1.0 + std::fabs(Bn[i])));
            for (int j = 0; j < 4; ++j)
                worstA = std::fmax(worstA, std::fabs(A[i][j] - An[i][j]) / (1.0 + std::fabs(An[i][j])));
        }
    }
    std::cout << "error relativo maximo  jacobianX = " << worstA << ",  jacobianU = " << worstB << "\n";
    const bool ok = worstA < 1.0e-6 && worstB < 1.0e-6;
    std::cout << (ok ? "TEST SUPERADO" : "TEST FALLIDO") << std::endl;
    return ok ? 0 : 1;
}
