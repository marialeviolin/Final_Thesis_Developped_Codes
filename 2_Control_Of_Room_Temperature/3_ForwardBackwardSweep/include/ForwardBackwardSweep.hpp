#pragma once

#include <string>
#include <vector>

#include "HeaterModel.hpp"
#include "State.hpp"

struct SweepOptions
{
    double tau0 = 5.0e3;        // paso fijo del gradiente
    int maxIter = 20000;
    double tolControl = 1.0e-4; // ||u* - u|| / ||u*||
    bool verbose = true;
    int printEvery = 500;
    double uMin = 0.0;          // potencia minima del calefactor [W]
    double uMax = 2000.0;       // potencia maxima del calefactor [W]
};

struct SweepResult
{
    std::vector<double> u;
    std::vector<State> X;
    std::vector<double> lambda;
    double J = 0.0;
    double errU = 0.0;
    int iterations = 0;
    bool converged = false;
    std::string reason;
    std::vector<double> Jhist, errHist, tauHist;
};

SweepResult forwardBackwardSweep(const HeaterModel& model, const State& x0,
                                 double Q, double R, double Qf, double T_ref,
                                 double dt, const std::vector<double>& u0,
                                 const SweepOptions& opt);