#pragma once

// Estado del sistema: X = [x, x_dot, theta, theta_dot]
// (en el codigo, "theta" es la desviacion phi respecto a la vertical hacia arriba)
struct State
{
    double x;          // posicion del carro [m]
    double x_dot;      // velocidad del carro [m/s]
    double theta;      // desviacion del pendulo respecto a la vertical, phi [rad]
    double theta_dot;  // velocidad angular [rad/s]
};

// Suma de dos estados (se usa en las formulas de Runge-Kutta)
inline State operator+(const State& a, const State& b)
{
    State r;
    r.x = a.x + b.x;
    r.x_dot = a.x_dot + b.x_dot;
    r.theta = a.theta + b.theta;
    r.theta_dot = a.theta_dot + b.theta_dot;
    return r;
}

// Escalar por estado
inline State operator*(double k, const State& a)
{
    State r;
    r.x = k * a.x;
    r.x_dot = k * a.x_dot;
    r.theta = k * a.theta;
    r.theta_dot = k * a.theta_dot;
    return r;
}
