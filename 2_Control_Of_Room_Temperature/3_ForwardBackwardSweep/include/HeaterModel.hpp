#pragma once

#include "State.hpp"
#include "Matrix.hpp"   

class HeaterModel
    {
        public:
        HeaterModel();

        // Devuelve la derivada de la temperatura
        State derivative(const State& state, double force) const;
        double JacobianX;
        double JacobianU; 


        private:
            double alpha_w, alpha_c, alpha_f, alpha_wi, alpha_d, cp, rho, S_wi, S_wwi, S_d, S_dw, S_f, S_c, S_w, k,V; 
                };