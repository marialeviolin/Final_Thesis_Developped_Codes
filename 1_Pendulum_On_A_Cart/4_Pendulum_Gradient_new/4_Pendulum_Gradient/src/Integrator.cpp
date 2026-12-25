#include "Integrator.hpp"

State rk4Step(const PendulumModel& model, const State& x, double u, double dt)
{
    const State k1 = model.derivatives(x, u);
    const State k2 = model.derivatives(x + (0.5 * dt) * k1, u);
    const State k3 = model.derivatives(x + (0.5 * dt) * k2, u);
    const State k4 = model.derivatives(x + dt * k3, u);
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}
