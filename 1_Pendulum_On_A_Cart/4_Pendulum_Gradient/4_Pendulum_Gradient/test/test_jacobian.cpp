// Verifica los jacobianos derivados a mano (tabla de la memoria) contra diferencias finitas.
//
// Compilar desde la carpeta del proyecto:
//   g++ -std=c++17 -Wall -Wextra -Iinclude test/test_jacobian.cpp src/PendulumModel.cpp src/Matrix.cpp src/Jacobian.cpp -o TestJacobian.exe
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>

#include "Jacobian.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

int main()
{
    const PendulumModel model;
    const double pi = std::acos(-1.0);

    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> U(-1.0, 1.0);

    // 1) Estados aleatorios en todo el rango de angulos [-pi, pi]
    double maxErrA = 0.0;   // error relativo maximo en A  (|dif| / max(1, |valor|))
    double maxErrB = 0.0;
    const int nTests = 100000;
    for (int n = 0; n < nTests; ++n)
    {
        State s;
        s.x = U(rng);
        s.x_dot = 3.0 * U(rng);
        s.theta = pi * U(rng);
        s.theta_dot = 6.0 * U(rng);
        const double u = 5.0 * U(rng);

        const Mat4 Aa = jacobianX(model, s, u);
        const Mat4 An = jacobianXNumeric(model, s, u);
        const Vec4 Ba = jacobianU(model, s, u);
        const Vec4 Bn = jacobianUNumeric(model, s, u);

        for (int i = 0; i < 4; ++i)
        {
            maxErrB = std::max(maxErrB, std::fabs(Ba[i] - Bn[i]) / std::max(1.0, std::fabs(Bn[i])));
            for (int j = 0; j < 4; ++j)
                maxErrA = std::max(maxErrA, std::fabs(Aa[i][j] - An[i][j]) / std::max(1.0, std::fabs(An[i][j])));
        }
    }
    std::cout << "Estados aleatorios (" << nTests << "), phi en [-pi, pi]:\n";
    std::cout << "  error relativo maximo en A = " << maxErrA << "\n";
    std::cout << "  error relativo maximo en B = " << maxErrB << "\n";

    // 2) En el equilibrio debe coincidir con la linealizacion A, B
    const State eq{0.0, 0.0, 0.0, 0.0};
    const LinearModel lin = model.linearize();
    const Mat4 A0 = jacobianX(model, eq, 0.0);
    const Vec4 B0 = jacobianU(model, eq, 0.0);
    double e0 = 0.0;
    for (int i = 0; i < 4; ++i)
    {
        e0 = std::max(e0, std::fabs(B0[i] - lin.B[i]));
        for (int j = 0; j < 4; ++j)
            e0 = std::max(e0, std::fabs(A0[i][j] - lin.A[i][j]));
    }
    std::cout << "En el equilibrio, |jacobiano - linearize()| maximo = " << e0 << "\n";

    // 3) Estado exactamente horizontal (cos = 0): no debe dar NaN ni infinito
    const State hor{0.0, 0.0, pi / 2.0, 1.0};
    const Mat4 Ah = jacobianX(model, hor, 0.0);
    bool finite = true;
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            finite = finite && std::isfinite(Ah[i][j]);
    std::cout << "En phi = pi/2 el jacobiano es finito: " << (finite ? "si" : "NO") << "\n";

    const bool ok = maxErrA < 1.0e-6 && maxErrB < 1.0e-6 && e0 < 1.0e-9 && finite;
    std::cout << (ok ? "TEST SUPERADO" : "TEST FALLIDO") << std::endl;
    return ok ? 0 : 1;
}
