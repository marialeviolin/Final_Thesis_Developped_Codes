#pragma once

#include "PendulumModel.hpp"
#include "State.hpp"

// Un paso de Runge-Kutta de 4o orden con la fuerza u constante durante el paso
State rk4Step(const PendulumModel& model, const State& x, double u, double dt);
