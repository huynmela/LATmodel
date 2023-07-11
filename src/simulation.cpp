/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>

#include "globals.h"

#include "init.h"
#include "lj_force.h"
#include "langevin_eom.h"
#include "update_neighborlist.h"
#include "make_bond.h"
#include "break_bond.h"

#include "simulation.h"

/* Initialize results arrays, resizes according to tobs*/
std::vector<double> KE(insteps - 0.1 * insteps);
std::vector<double> PE(insteps - 0.1 * insteps);
std::vector<std::vector<std::vector<double>>> positions(steps);
std::vector<std::vector<std::vector<double>>> velocities(steps);
std::vector<double> T(steps);
bool neighborlist_updated = true; // Flag for neighborlist recalculation

Result result(KE, PE, positions, velocities, T, bond_list); //, VACF); // store arrays in results struct

/* Run the simulation */
Result simulation(  std::vector<std::vector<double>>& pos,
                    std::vector<std::vector<double>>& vel, 
                    double& energy,
                    std::vector<std::vector<double>>& f,
                    std::vector<std::vector<double>>& f1,
                    std::vector<std::vector<int>>& neighborlist,
                    std::vector<std::vector<double>>& bond_list) {

    // Start simulation
    int count = 0;

    for (int step = 0; step < steps; ++step) { // runs simulation for all timesteps
        std::cout << "Timestep: " << step << std::endl;
        //Update the neighborlist if flag is set
        update_neighborlist(pos, neighborlist, neighborlist_updated);

        if (neighborlist_updated) {
            // Clear forces before recalculating them, ensures only between i and j particles
            for (auto& forces : f) {
                forces[0] = 0.0;
                forces[1] = 0.0;
            }
            // Recalculate forces for particles in the updated neighborlist
            LJForceResults lj_force_results = lj_force(f, pos, neighborlist, bond_list);
            energy = lj_force_results.energy;
        }

        // Make and break bonds after neighborlist update
        make_bond(pos, neighborlist, bond_list);
        break_bond(pos, neighborlist, bond_list);

        // Calculate equations of motion using Langevin equations
        LangevinResults EOM = langevin_eom(pos, vel, energy, f, f1, neighborlist, neighborlist_updated, bond_list);

        // Get the results of the EOM
        std::vector<std::vector<double>> xi = EOM.pos;
        std::vector<std::vector<double>> vi = EOM.vel;
        double ei = EOM.energy;
        std::vector<std::vector<double>> fi = EOM.f1;
        
        // calculate total velocity squared
        double sumv2 = 0.0;
        for (const auto& v : vi) {
            sumv2 += v[0] * v[0] + v[1] * v[1];
        }

        // Save bond_list, position, velocities and temperatures
        result.bond_list = bond_list;
        result.positions[step] = xi;
        result.velocities[step] = vi;
        result.T[step] = sumv2 / (2 * N);

        // Save energies
        if (step % tau == 0 && step > (0.1 * steps)) {
            result.PE[count] = ei;
            result.KE[count] = 0.5 * sumv2;
            count++;
        }

        vel = vi;
        pos = xi;
        f = f1;
        f1 = fi;
    }

    return result;
}