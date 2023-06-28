/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#define _USE_MATH_DEFINES
#include "lj_force.h"
#include "langevin_eom.h"
#include "simulation.h"
#include "globals.h"
#include <random>
#include <cmath>

LangevinResults langevin_eom( std::vector<std::vector<double>>& pos, 
                                std::vector<std::vector<double>>& vel, 
                                double& energy, 
                                std::vector<std::vector<double>>& f, 
                                std::vector<std::vector<double>>& f1) {
    LangevinResults langevinresults(pos, vel, energy, f1);
    
    // Calculate random forces
    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<> dist(0, std::sqrt(T_desired * delt * friction_coef / 2.0));

    std::vector<std::vector<double>> random_forces(pos.size(), std::vector<double>(2));

    for (int i = 0; i < pos.size(); i++) {
        random_forces[i][0] = dist(gen);
        random_forces[i][1] = dist(gen);
    }

    f = lj_force(f, pos).forces;

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f[i][0] * delt / 2.0 - friction_coef * vel[i][0] * delt / 2.0 + random_forces[i][0];
        vel[i][1] += f[i][1] * delt / 2.0 - friction_coef * vel[i][1] * delt / 2.0 + random_forces[i][1];
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
    }
    LJForceResults LJi = lj_force(f1, pos);

    f1 = LJi.forces;
    energy = LJi.energy;

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f1[i][0] * delt / 2.0 - friction_coef * vel[i][0] * delt / 2.0 + random_forces[i][0];
        vel[i][1] += f1[i][1] * delt / 2.0 - friction_coef * vel[i][1] * delt / 2.0 + random_forces[i][1];
    }

    langevinresults.energy = energy;
    langevinresults.pos = pos;
    langevinresults.vel = vel;
    langevinresults.f1 = f1;

    return langevinresults;
}