#include "Integrator.hpp"

State rk4Step(const HeaterModel& model, const State& state, double force, double dt)
{

    const State k1 = model.derivative(state, force);
    const State k2 = model.derivative(state + (0.5 * dt) * k1, force);
    const State k3 = model.derivative(state + (0.5 * dt) * k2, force);
    const State k4 = model.derivative(state + dt * k3, force);

    return state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
}
