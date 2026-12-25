// Comprueba las derivadas a mano del coste y el gradiente del metodo.
// (Las diferencias finitas SOLO se usan aqui, como verificacion.)
//
// Compilar desde la carpeta del proyecto:
//   g++ -std=c++17 -Wall -Wextra -Iinclude test/test_cost.cpp src/PendulumModel.cpp src/Integrator.cpp src/Matrix.cpp src/ForwardPass.cpp src/AdjointPass.cpp src/CostFunction.cpp -o TestCost.exe
#include <cmath>
#include <iostream>
#include <vector>

#include "AdjointPass.hpp"
#include "CostFunction.hpp"
#include "ForwardPass.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"

namespace
{
bool check(const char* name, double err, double tol)
{
    const bool ok = err < tol;
    std::cout << (ok ? "  [ok]   " : "  [FALLO] ") << name << ": " << err << "\n";
    return ok;
}

// Error maximo de dFdx, dFdu, dFduu, dPhidx frente a diferencias finitas
double derivativeError(const CostFunction& c)
{
    const State x{0.3, -0.2, 0.4, 0.5};
    const double u = 0.7, h = 1.0e-6;
    double err = 0.0;

    const Vec4 gx = c.dFdx(x, u), px = c.dPhidx(x);
    for (int i = 0; i < 4; ++i)
    {
        Vec4 vp = toVec(x), vm = toVec(x);
        vp[i] += h;
        vm[i] -= h;
        err = std::fmax(err, std::fabs(gx[i] - (c.F(toState(vp), u) - c.F(toState(vm), u)) / (2 * h)));
        err = std::fmax(err, std::fabs(px[i] - (c.Phi(toState(vp)) - c.Phi(toState(vm))) / (2 * h)));
    }
    err = std::fmax(err, std::fabs(c.dFdu(x, u) - (c.F(x, u + h) - c.F(x, u - h)) / (2 * h)));
    err = std::fmax(err, std::fabs(c.dFduu(x, u) - (c.dFdu(x, u + h) - c.dFdu(x, u - h)) / (2 * h)));
    return err;
}

// Gradiente del metodo g[k] frente a diferencias finitas del coste discreto J(u)
double gradientError(const PendulumModel& model, const CostFunction& c, double dt, int N)
{
    const State x0{0.0, 0.0, 0.1, 0.0};
    std::vector<double> u(N);
    for (int k = 0; k < N; ++k)
        u[k] = 0.5 * std::sin(0.3 * k);

    const std::vector<State> X = forwardPass(model, x0, u, dt);
    const std::vector<Vec4> lam = adjointPass(model, X, u, c, dt);
    const std::vector<double> g = controlGradient(model, X, lam, u, c);

    double err = 0.0, ref = 0.0;
    const double h = 1.0e-6;
    for (int k = 0; k < N; k += 5)
    {
        std::vector<double> up = u, um = u;
        up[k] += h;
        um[k] -= h;
        const double Jp = computeCost(forwardPass(model, x0, up, dt), up, c, dt);
        const double Jm = computeCost(forwardPass(model, x0, um, dt), um, c, dt);
        const double gnum = (Jp - Jm) / (2 * h) / dt;   // dJ/du_k = g_k * dt
        err = std::fmax(err, std::fabs(g[k] - gnum));
        ref = std::fmax(ref, std::fabs(gnum));
    }
    return err / ref;
}
}  // namespace

int main()
{
    const PendulumModel model;
    bool ok = true;

    Mat4 Q = identity();
    Q[0][0] = 2.0;
    Mat4 Qf = zeros();
    Qf[0][0] = 3.0;
    Qf[2][2] = 10.0;
    Qf[3][3] = 1.0;
    const QuadraticCost quad(Q, 1.5, Qf);
    const NonQuadraticCost nonq(1.0, 2.0, 3.0, 0.5, 1.0, 2.0, 1.0, 0.5, 4.0, 0.3);

    std::cout << "Derivadas del coste frente a diferencias finitas:\n";
    ok &= check("QuadraticCost", derivativeError(quad), 1.0e-6);
    ok &= check("NonQuadraticCost", derivativeError(nonq), 1.0e-6);

    std::cout << "Gradiente g del metodo frente a dJ/du (error relativo; debe bajar ~4x al dividir dt por 2):\n";
    const double e1 = gradientError(model, quad, 0.01, 100);
    const double e2 = gradientError(model, quad, 0.005, 200);
    ok &= check("QuadraticCost dt=0.01", e1, 1.0e-3);
    ok &= check("QuadraticCost dt=0.005", e2, e1);
    const double n1 = gradientError(model, nonq, 0.01, 100);
    const double n2 = gradientError(model, nonq, 0.005, 200);
    ok &= check("NonQuadraticCost dt=0.01", n1, 1.0e-3);
    ok &= check("NonQuadraticCost dt=0.005", n2, n1);

    std::cout << "Condicion final lambda(T) = dPhi/dx(T):\n";
    {
        const State x0{0.0, 0.0, 0.1, 0.0};
        const std::vector<double> u(50, 0.2);
        const std::vector<State> X = forwardPass(model, x0, u, 0.01);
        const std::vector<Vec4> lam = adjointPass(model, X, u, nonq, 0.01);
        const Vec4 ref = nonq.dPhidx(X[50]);
        double e = 0.0;
        for (int i = 0; i < 4; ++i)
            e = std::fmax(e, std::fabs(lam[50][i] - ref[i]));
        ok &= check("NonQuadraticCost", e, 1.0e-14);
    }

    std::cout << (ok ? "TEST SUPERADO" : "TEST FALLIDO") << std::endl;
    return ok ? 0 : 1;
}
