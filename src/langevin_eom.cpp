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
                             bool& neighborlist_updated//,
                             //std::vector<std::vector<double>>& bond_list
) {
    LangevinResults langevinresults(pos, vel, energy, f1);

    // Calculate forces
    f = lj_force(f, pos, neighborlist).forces;

    // Calculate random forces
    std::random_device rd;
    std::mt19937 gen(rd());
    std::normal_distribution<> dist(0, std::sqrt(T_desired * delt * friction_coef / 2.0));
    std::vector<std::vector<double>> random_forces(pos.size(), std::vector<double>(2));

    for (int i = 0; i < pos.size(); i++) {

        random_forces[i][0] = dist(gen);
        random_forces[i][1] = dist(gen);

        // Update velocities (first half-step)
        vel[i][0] += 0.5 * f[i][0] * delt - friction_coef * vel[i][0] * delt / 2 + random_forces[i][0];
        vel[i][1] += 0.5 * f[i][1] * delt - friction_coef * vel[i][1] * delt / 2 + random_forces[i][1];

        // Update positions at full step
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;

        // Check if the neighborlist needs to be updated based on particle displacement
        for (int j = 0; j < N; j++) {

            double xr = pos[i][0] - pos[j][0];
            xr = xr - length * round(xr / length);
            double yr = pos[i][1] - pos[j][1];
            yr = yr - length * round(yr / length);

            double r = sqrt(xr * xr + yr * yr);

            if (r > (rcut + skin)) {
                neighborlist_updated = true; // Set the flag to update the neighborlist
                break; // Exit inner loop since neighborlist needs updating
            }
        }
    }
    // Update the forces if the flag is set
    if (neighborlist_updated) {
        update_neighborlist(pos, neighborlist, neighborlist_updated);
        // Recalculate forces for particles in the updated neighborlist
        LJForceResults LJi = lj_force(f1, pos, neighborlist);
        f1 = LJi.forces;
        energy = LJi.energy;
        // Reset flag to false since neighborlist is now updated
        neighborlist_updated = false;
    }
    // Update velocities at the next half step
    for (int m = 0; m < N; m++) {
        // Update velocities (second half-step)
        vel[m][0] += 0.5 * f1[m][0] * delt - friction_coef * vel[m][0] * delt / 2 + random_forces[m][0];
        vel[m][1] += 0.5 * f1[m][1] * delt - friction_coef * vel[m][1] * delt / 2 + random_forces[m][1];
    }

    // Store results in struct 
    langevinresults.energy = energy;
    langevinresults.pos = pos;
    langevinresults.vel = vel;
    langevinresults.f1 = f1;

    return langevinresults;
}

