#include "Jacobian.hpp"

Vec4 toVec(const State& s)
{
    return {s.x, s.x_dot, s.theta, s.theta_dot};
}

State toState(const Vec4& v)
{
    State s;
    s.x = v[0];
    s.x_dot = v[1];
    s.theta = v[2];
    s.theta_dot = v[3];
    return s;
}