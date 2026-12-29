#pragma once

#include <vector>

#include "HeaterModel.hpp"
#include "State.hpp"

// Integra la ecuacion de estado hacia delante (RK4). Devuelve N+1 estados.
std::vector<State> forwardPass(const HeaterModel& model, const State& x0,
                               const std::vector<double>& u, double dt);

// J = int( 1/2 Q (T - T_ref)^2 + 1/2 R (u - u_eq)^2 ) dt + 1/2 Qf (T(tf) - T_ref)^2
double computeCost(const HeaterModel& model, const std::vector<State>& X,
                   const std::vector<double>& u, double Q, double R, double Qf,
                   double T_ref, double dt);