#pragma once

#include <vector>

#include "CostFunction.hpp"
#include "Matrix.hpp"
#include "PendulumModel.hpp"
#include "State.hpp"

std::vector<Vec4> adjointPass(const PendulumModel& model, const std::vector<State>& X,
                              const std::vector<double>& u, const CostFunction& cost,
                              double dt);

std::vector<double> controlGradient(const PendulumModel& model, const std::vector<State>& X,
                                    const std::vector<Vec4>& lambda,
                                    const std::vector<double>& u, const CostFunction& cost);

std::vector<double> solveControlEquation(const std::vector<State>& X, const std::vector<double>& u,
                                         const std::vector<double>& g, const CostFunction& cost);
