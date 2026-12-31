#pragma once

// Controlador PID para el angulo phi del pendulo (referencia phi_ref, normalmente 0 = vertical).
//
//   e(t) = phi_ref - phi(t)
//   u(t) = Kp * e(t)  +  Ki * integral_0^t e(tau) dtau  +  Kd * de/dt          (u = fuerza F sobre el carro)
//
// Version discreta (paso de tiempo dt):
//   e_k      = phi_ref - phi_k
//   I_k      = I_{k-1} + e_k * dt                (integral acumulada, regla rectangular)
//   de/dt    = -phi_dot_k                        (phi_ref es constante, y phi_dot ya es una variable
//                                                 de estado: no hace falta derivar numericamente)
//   u_k      = Kp * e_k + Ki * I_k + Kd * (de/dt)_k
//
// OJO: update() MODIFICA la integral guardada. Hay que llamarla UNA sola vez por paso de tiempo.
class PIDController
{
public:
    PIDController(double Kp, double Ki, double Kd, double phi_ref = 0.0)
        : Kp_(Kp), Ki_(Ki), Kd_(Kd), ref_(phi_ref) {}

    // Devuelve la fuerza F [N] para el estado (phi, phi_dot) y avanza la integral un paso dt.
    double update(double phi, double phi_dot, double dt)
    {
        const double e     = ref_ - phi;     // error
        const double e_dot = -phi_dot;       // derivada del error
        integral_ += e * dt;                 // integral acumulada del error
        return Kp_ * e + Ki_ * integral_ + Kd_ * e_dot;
    }

    void reset() { integral_ = 0.0; }

private:
    double Kp_, Ki_, Kd_;   // ganancias
    double ref_;            // referencia de phi
    double integral_ = 0.0; // "memoria" del controlador: integral del error hasta ahora
};
