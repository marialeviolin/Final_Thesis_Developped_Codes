// Verifica la Riccati estacionaria (P) que se usa como coste terminal en ventanas cortas.
//
// Compilar desde la carpeta del proyecto:
//   g++ -std=c++17 -Wall -Wextra -Iinclude test/test_riccati.cpp src/PendulumModel.cpp src/Matrix.cpp src/Riccati.cpp -o TestRiccati.exe
#include <cmath>
#include <iostream>

#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "Riccati.hpp"

int main()
{
    const PendulumModel model;
    const LinearModel lin = model.linearize();
    const Mat4 Q = identity();
    const double R = 1.0;

    const Mat4 P = steadyStateRiccati(lin, Q, R);
    const double res = riccatiResidual(lin, Q, R, P);

    double asym = 0.0;      // P debe ser simetrica
    double minDiag = 1e30;  // y definida positiva (diagonal > 0 como minimo)
    for (int i = 0; i < 4; ++i)
    {
        minDiag = std::fmin(minDiag, P[i][i]);
        for (int j = 0; j < 4; ++j)
            asym = std::fmax(asym, std::fabs(P[i][j] - P[j][i]));
    }

    // Lazo cerrado A - B K con K = R^-1 B^T P: debe ser estable. Se comprueba integrando
    // X_dot = (A - B K) X desde un estado cualquiera y viendo que decae.
    const Vec4 PB = multiply(P, lin.B);
    Vec4 x = {0.0, 0.0, 0.1, 0.0};
    const double h = 1.0e-3;
    auto f = [&](const Vec4& v) {
        double u = 0.0;
        for (int i = 0; i < 4; ++i)
            u -= PB[i] * v[i] / R;
        const Vec4 Av = multiply(lin.A, v);
        Vec4 r;
        for (int i = 0; i < 4; ++i)
            r[i] = Av[i] + lin.B[i] * u;
        return r;
    };
    for (int n = 0; n < 20000; ++n)   // 20 s con RK4
    {
        const Vec4 k1 = f(x);
        Vec4 t2, t3, t4;
        for (int i = 0; i < 4; ++i) t2[i] = x[i] + 0.5 * h * k1[i];
        const Vec4 k2 = f(t2);
        for (int i = 0; i < 4; ++i) t3[i] = x[i] + 0.5 * h * k2[i];
        const Vec4 k3 = f(t3);
        for (int i = 0; i < 4; ++i) t4[i] = x[i] + h * k3[i];
        const Vec4 k4 = f(t4);
        for (int i = 0; i < 4; ++i) x[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    const double xn = std::fabs(x[0]) + std::fabs(x[1]) + std::fabs(x[2]) + std::fabs(x[3]);

    std::cout << "residuo de la ecuacion algebraica de Riccati = " << res << "\n";
    std::cout << "asimetria de P = " << asym << ", minimo de la diagonal = " << minDiag << "\n";
    std::cout << "lazo cerrado: |x(20 s)| = " << xn << " (partiendo de phi = 0.1)\n";

    const bool ok = res < 1.0e-9 && asym < 1.0e-12 && minDiag > 0.0 && xn < 1.0e-6;
    std::cout << (ok ? "TEST SUPERADO" : "TEST FALLIDO") << std::endl;
    return ok ? 0 : 1;
}
