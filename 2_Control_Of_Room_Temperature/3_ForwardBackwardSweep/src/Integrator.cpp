#include "Integrator.hpp"


State euler(const HeaterModel& model, const State& state, double force, double dt){

   State r;
   r.x=state.x*(1+model.A*dt)+model.B*dt*(force+model.k*model.T_ext);
   return r;
}