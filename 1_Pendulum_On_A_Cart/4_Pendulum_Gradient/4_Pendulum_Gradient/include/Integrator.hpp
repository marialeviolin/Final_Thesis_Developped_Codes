#pragma once
#include "State.hpp"
#include "PendulumModel.hpp"
State rk4Step(const PendulumModel& model, const State& state, double force, double dt);
