#include <iostream>
#include <fstream>
#include <cmath>
#include <string>

#include "State.hpp"
#include "HeaterModel.hpp"
#include "Integrator.hpp"
#include "Riccati.hpp"
#include "LQRController.hpp"
#include "CostFunction.hpp"

int main()
{
    HeaterModel model;
    
    const double Q=1;
    const double R = 1.0 / (2000.0 * 2000.0);
    const double Tref= 290;
        const double u_eq=-(model.Tref*model.A+model.C)/(model.B);
    double J=0.0;

    const double P=computeLQRGain(model,Q,R);

    std::cout<<"P= "<<P<<std::endl;

     State state;
     
     state.x=270.0;

    const double dt = 1; //pasodel tiempo
    const double t_final = 900;
    const int n_steps= static_cast<int>(std::round(t_final/dt));


        std::ofstream file("results.csv");
    if (!file.is_open()) {
        std::cerr << "ERROR: no se pudo abrir results.csv (¿esta abierto en Excel?)" << std::endl;
    return 1;
}
    file << "t,T,Power,J\n";

    double u=LQRController(model,P,state,R,u_eq,Tref);


std::cout << "F(0) = " << u << std::endl;
for (int i = 0; i <= n_steps; ++i)
{
    const double t = i * dt;
    const double u=LQRController(model,P,state,R,u_eq,Tref);   // F = -K x, se recalcula en cada paso


 if (i % 1 == 0) {   
    file << t << "," << state.x << "," << u << ","<<J<<"\n";}

    const State state_next = euler(model, state, u, dt);
    J += 0.5 * dt * (stageCost(model, state, u, Q, R, Tref) + stageCost(model, state_next, u, Q, R, Tref));
    state=state_next;
}
       file.close();

    // Copiar el CSV al directorio de LaTeX (sobrescribe el anterior)
    const std::string destino =
         R"(\\wsl.localhost\Ubuntu\home\marie_curry\latex_projects\Template\FiguresPractical\results.csv)";

    std::ifstream src("results.csv", std::ios::binary);
    std::ofstream dst(destino, std::ios::binary);
    if (src && dst && dst << src.rdbuf()) {
        std::cout << "CSV copiado a " << destino << std::endl;
    } else {
        std::cerr << "ERROR: no se pudo copiar el CSV a " << destino << std::endl;
    }


    std::cout << "Estado final: x=" << state.x <<  std::endl;



    return 0;
}

