#include "LQRController.hpp"

        double LQRController(const HeaterModel&model, const double P, const State& state, const double R, const double u_eq, const double Tref){
            
            double K=-model.B*P/R;
            double delta_u= K*(state.x-Tref);
            double u = u_eq + delta_u;

            return u;
        }
 