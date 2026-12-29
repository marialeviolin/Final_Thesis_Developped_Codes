#pragma once

#include "HeaterModel.hpp"
#include "State.hpp"

// Integrando del coste (mismo criterio que el forward-backward sweep):
//   L = 1/2 Q (T - T_ref)^2 + 1/2 R (u - u_eq)^2
double stageCost(const HeaterModel& model, const State& state, double power,
                 double Q, double R, double T_ref);