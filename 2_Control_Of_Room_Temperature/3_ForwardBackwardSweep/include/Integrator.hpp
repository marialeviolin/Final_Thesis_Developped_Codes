#pragma once

#include "State.hpp"
#include "HeaterModel.hpp"

// Runge-Kutta steps

State euler(const HeaterModel& model, const State& state, double force, double dt);