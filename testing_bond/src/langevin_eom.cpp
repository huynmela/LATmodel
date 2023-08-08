/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#define _USE_MATH_DEFINES
#include "lj_force.h"
#include "langevin_eom.h"
#include "simulation.h"
#include "globals.h"

#include <random>
#include <cmath>

LangevinResults langevin_eom(std::vector<std::vector<double>>& pos,
                             std::vector<std::vector<double>>& vel,
                             double& energy,
                             std::vector<std::vector<double>>& f,
                             std::vector<std::vector<double>>& f1,
                             std::vector<std::vector<int>>& bond_list, 
                            double& T_desired) {
    LangevinResults langevinresults(pos, vel, energy, f1);

    //// Calculate forces
    f = lj_force(f, pos, bond_list).forces;

    //// calculate random forces
    // std::random_device rd;
    // std::mt19937 gen(rd());
    // std::normal_distribution<> dist(0, std::sqrt(t_desired * delt * friction_coef / 2.0));
    //std::vector<std::vector<double>> random_forces(pos.size(), std::vector<double>(2));

    // for (int i = 0; i < N; i++) {

    //     random_forces[i][0] = dist(gen);
    //     random_forces[i][1] = dist(gen);

    //     //Update velocities (first half-step)
    //    vel[i][0] += 0.5 * f[i][0] * delt - friction_coef * vel[i][0] * delt / 2 + random_forces[i][0];
    //    vel[i][1] += 0.5 * f[i][1] * delt - friction_coef * vel[i][1] * delt / 2 + random_forces[i][1];

    //     //Update positions at full step
    //    pos[i][0] += vel[i][0] * delt;
    //    pos[i][1] += vel[i][1] * delt;
    //}

    //// Recalculate forces for particles in the updated neighborlist
    LJForceResults LJi = lj_force(f1, pos, bond_list);
    f1 = LJi.forces;
    energy = LJi.energy;
 
    //// Update velocities at the next half step
    //for (int m = 0; m < N; m++) {
    //    // update velocities (second half-step)
    //    vel[m][0] += 0.5 * f1[m][0] * delt - friction_coef * vel[m][0] * delt / 2 + random_forces[m][0];
    //    vel[m][1] += 0.5 * f1[m][1] * delt - friction_coef * vel[m][1] * delt / 2 + random_forces[m][1];
    //}

    //// Store results in struct 
    langevinresults.energy = energy;
    //langevinresults.pos = pos;
    //langevinresults.vel = vel;
    langevinresults.f1 = f1;

    return langevinresults;
}

