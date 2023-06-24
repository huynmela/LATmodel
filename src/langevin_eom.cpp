#include "langevin_eom.h"
#include "lj_force.h"
#include <random>
#include <cmath>

void langevinEquationsOfMotion( std::vector<std::vector<double>>& pos, 
                                std::vector<std::vector<double>>& vel, 
                                double& energy, std::vector<std::vector<double>>& f, 
                                std::vector<std::vector<double>>& f1, double length, 
                                double friction_coef, double T_desired, double delt) {
                                    
    // Calculate random forces
    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<> dist(0, std::sqrt(T_desired * delt * friction_coef / 2.0));

    std::vector<std::vector<double>> random_forces(pos.size(), std::vector<double>(2));

    for (int i = 0; i < pos.size(); i++) {
        random_forces[i][0] = dist(gen);
        random_forces[i][1] = dist(gen);
    }

    f = force_calc(length, f, pos);

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f[i][0] * delt / 2.0 - friction_coef * vel[i][0] * delt / 2.0 + random_forces[i][0];
        vel[i][1] += f[i][1] * delt / 2.0 - friction_coef * vel[i][1] * delt / 2.0 + random_forces[i][1];
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
    }

    f1 = force_calc(length, f1, pos);

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f1[i][0] * delt / 2.0 - friction_coef * vel[i][0] * delt / 2.0 + random_forces[i][0];
        vel[i][1] += f1[i][1] * delt / 2.0 - friction_coef * vel[i][1] * delt / 2.0 + random_forces[i][1];
    }

    energy = f1[0][1];
}