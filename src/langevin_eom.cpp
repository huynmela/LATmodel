/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#define _USE_MATH_DEFINES
#include "lj_force.h"
#include "langevin_eom.h"
#include "simulation.h"
#include "globals.h"
#include "update_neighborlist.h"

#include <random>
#include <cmath>

LangevinResults langevin_eom(std::vector<std::vector<double>>& pos,
                             std::vector<std::vector<double>>& vel,
                             double& energy,
                             std::vector<std::vector<double>>& f,
                             std::vector<std::vector<double>>& f1,
                             std::vector<std::vector<int>>& neighborlist,
                             bool& neighborlist_updated,
                             std::vector<std::vector<double>>& bond_list) {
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

    // Calculate forces
    f = lj_force(f, pos, neighborlist, bond_list).forces;

    for (int i = 0; i < pos.size(); i++) {
        // Update velocities (first half-step)
        vel[i][0] += 0.5 * f[i][0] * delt - friction_coef * vel[i][0] * delt / 2 + random_forces[i][0];
        vel[i][1] += 0.5 * f[i][1] * delt - friction_coef * vel[i][1] * delt / 2 + random_forces[i][1];

        // Update positions
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
        
        // Calculate new forces
        f1 = lj_force(f1, pos, neighborlist, bond_list).forces;

        // Update velocities (second half-step)
        vel[i][0] += 0.5 * f1[i][0] * delt - friction_coef * vel[i][0] * delt / 2 + random_forces[i][0];
        vel[i][1] += 0.5 * f1[i][1] * delt - friction_coef * vel[i][1] * delt / 2 + random_forces[i][1];
    }

    LJForceResults LJi = lj_force(f1, pos, neighborlist, bond_list);

    f1 = LJi.forces;
    energy = LJi.energy;

    // Store results in struct 
    langevinresults.energy = energy;
    langevinresults.pos = pos;
    langevinresults.vel = vel;
    langevinresults.f1 = f1;

    return langevinresults;
}