/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>
#include <ctime>

#include "globals.h"
#include "lj_force.h"
#include "langevin_eom.h"
#include "make_break_bond.h"

#include "simulation.h"
#include <main.cpp>

int bond_counts = 0;

/* Initialize results arrays, resizes according to tobs*/
std::vector<double> KE(steps);
std::vector<double> PE(steps);
std::vector<std::vector<std::vector<double>>> positions(steps);
std::vector<std::vector<std::vector<double>>> velocities(steps);
std::vector<double> T(steps);
Result result(KE, PE, positions, velocities, T);//, bond_list); //, VACF); // store arrays in results struct

/* Run the simulation */
Result simulation(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    std::vector<std::vector<int>>& neighborlist,
    bool& neigborlist_updated,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<int>& nbond,
    std::vector<std::vector<int>>& bond_list,
    int& total_bond,
    std::vector<int>& make_count,
    std::vector<int>& break_count) {
    
    for (int step = 0; step < steps; step++) { // runs simulation for all timesteps
        std::cout << "Timestep: " << step << std::endl;

        // Update the neighborlist
        if (neighborlist_updated) {
            for (int i = 0; i < N; i++) { // a given particle i
                for (int j = 0; j < N; j++){ // go
                    neighborlist[i][j] = 0; // zero number of neighbors for particle i and their indices
                }
            }
        }

        // Make and break bonds after neighborlist update
        make_break_bond(pos, T_desired, rxn_cutoff, nbond, bond_list, total_bond,
            make_count, break_count);

        // Update neighborlist if flagged
        if (neighborlist_updated) {
            update_neighborlist(pos, neighborlist, neighborlist_updated);
            // Recalculate forces for particles in the updated neighborlist
            LJForceResults lj_force_results = lj_force(f, pos, neighborlist, bond_list);
            energy = lj_force_results.energy;
            f1 = lj_force_results.forces;
        }

        // Calculate equations of motion
        LangevinResults EOM = langevin_eom(pos, vel, energy, f, f1, neighborlist, neighborlist_updated, bond_list);//, bond_list);
        
        // NewtonResults EOM = newton_eom(pos, vel, energy, f, f1, neighborlist, neighborlist_updated); // only for neighbor list test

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

        // Save bond_list, position, velocities, energies, and temperatures
        //result.bond_list = bond_list;
        result.positions[step] = xi;
        result.velocities[step] = vi;
        result.T[step] = sumv2 / (2 * N);
        result.PE[step] = ei;
        result.KE[step] = 0.5 * sumv2;


        vel = vi;
        pos = xi;
        f = f1;
        f1 = fi;
    }

    return result;
}