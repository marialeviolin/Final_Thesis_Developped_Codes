#pragma once

#include "State.hpp"
#include "HeaterModel.hpp"

double computeLQRGain(const HeaterModel&model, const double Q, const double R);