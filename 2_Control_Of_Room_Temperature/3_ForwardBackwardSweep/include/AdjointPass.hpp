#pragma once

#include <vector>

#include "HeaterModel.hpp"
#include "State.hpp"

// Integra la ecuacion adjunta hacia atras (RK4). Devuelve N+1 valores de lambda.
std::vector<double> adjointPass(const HeaterModel& model, const std::vector<State>& X,
                                const std::vector<double>& u, double Q, double Qf,
                                double T_ref, double dt);

// g = dH/du = R (u - u_eq) + B * lambda   (N valores)
std::vector<double> controlGradient(const HeaterModel& model,
                                    const std::vector<double>& lambda,
                                    const std::vector<double>& u, double R, double T_ref);