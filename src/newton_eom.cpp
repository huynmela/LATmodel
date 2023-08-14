/* ----------------------------------------------------------------------
Calculates the equations of motion using Newton's EOM with the velocity Verlet. 
Primary use of this script is to confirm neighbor list functionality as it 
does not introduce random variables.
---------------------------------------------------------------------- */
#include <cmath>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <fstream>

#include "lj_force.h"
#include "newton_eom.h"
#include "simulation.h"
#include "globals.h"
#include "update_neighborlist.h"

NewtonResults newton_eom(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    std::vector<std::vector<int>>& neighborlist,
    bool& neighborlist_updated,
    std::vector<std::vector<int>>& bond_list) {

    NewtonResults newtonresults(pos, vel, energy, f1);
    
    f = lj_force(f, pos, neighborlist, bond_list).forces;
    
    for (int i = 0; i < N; i++) {
        
        // Update velocities at half step
        vel[i][0] += f[i][0] * delt / 2.0;
        vel[i][1] += f[i][1] * delt / 2.0;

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
        LJForceResults lj_force_results = lj_force(f, pos, neighborlist, bond_list);
        energy = lj_force_results.energy;
        f1 = lj_force_results.forces;
        // Reset flag to false since neighborlist is now updated
        neighborlist_updated = false;
    }

    // Update velocities at the next half step
    for (int m = 0; m < N; m++) {
        vel[m][0] += f1[m][0] * delt / 2.0;
        vel[m][1] += f1[m][1] * delt / 2.0;
    }

    // Store results in struct 
    newtonresults.energy = energy;
    newtonresults.pos = pos;
    newtonresults.vel = vel;
    newtonresults.f1 = f1;

    return newtonresults;
}
