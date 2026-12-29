#pragma once
struct State{
        double x;

};


inline State operator+(const State& a, const State& b)
{
    State r;
    r.x = a.x + b.x;
    return r;
}

// Escalar por estado
inline State operator*(double k, const State& a)
{
    State r;
    r.x = k * a.x;
    return r;
}




