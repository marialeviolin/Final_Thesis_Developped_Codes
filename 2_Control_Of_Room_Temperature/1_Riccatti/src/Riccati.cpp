#include "Riccati.hpp"
#include "HeaterModel.hpp"

#include <cmath>


double computeLQRGain(const HeaterModel& model, const double Q, const double R){

    double P=R/(model.B*model.B)*(model.A+std::sqrt((model.A*model.A)+Q*model.B*model.B/R));
    return P;
    
}