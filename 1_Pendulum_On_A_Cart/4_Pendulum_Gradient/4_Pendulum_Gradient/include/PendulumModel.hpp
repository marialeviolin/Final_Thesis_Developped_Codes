#pragma once
#include "State.hpp"
#include "LinearModel.hpp"
class PendulumModel{ public: PendulumModel(); State derivatives(const State& state, double force) const; LinearModel linearize() const;
 private: double M,m,b,l,I,g; };
