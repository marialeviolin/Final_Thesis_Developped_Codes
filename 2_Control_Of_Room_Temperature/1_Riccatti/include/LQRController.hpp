#pragma once

#include "State.hpp"
#include "HeaterModel.hpp"


        double LQRController(const HeaterModel& model, const double P, const State& state, const double R, const double u_eq, const double Tref);
 