#pragma once

#include "State.hpp"
#include "PendulumModel.hpp"

// Un paso de Runge-Kutta de 4o orden: avanza el estado dt segundos
// manteniendo la fuerza constante durante el paso.
State rk4Step(const PendulumModel& model, const State& state, double force, double dt);
