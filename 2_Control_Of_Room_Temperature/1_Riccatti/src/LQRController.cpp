#include "LQRController.hpp"

        double LQRController(const HeaterModel&model, const double P, const State& state, const double R, const double u_eq){
            
            double K=-model.B*P/R;
            double delta_u= K*state.x;
            double u = u_eq - delta_u;

            return u;
        }
 