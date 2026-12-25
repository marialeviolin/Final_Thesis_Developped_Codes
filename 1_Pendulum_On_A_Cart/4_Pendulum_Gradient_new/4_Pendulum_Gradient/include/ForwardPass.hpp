#pragma once

#include <vector>

#include "CostFunction.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

std::vector<State> forwardPass(const PendulumModel& model, const State& x0,
                               const std::vector<double>& u, double dt);

double computeCost(const std::vector<State>& X, const std::vector<double>& u,
                   const CostFunction& cost, double dt);
