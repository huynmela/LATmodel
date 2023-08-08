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
int bond_counts = 0;
Result simulation(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    double& T_desired,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<int>& nbond,
    std::vector<std::vector<int>>& bond_list,
    int& total_bond,
    std::vector<int>& make_count,
    std::vector<int>& break_count
) {

    /* Initialize results arrays, resizes according to tobs*/
    std::vector<double> KE(steps);
    std::vector<double> PE(steps);
    std::vector<std::vector<std::vector<double>>> positions(steps);
    std::vector<std::vector<std::vector<double>>> velocities(steps);
    std::vector<double> T(steps);

    Result result(KE, PE, positions, velocities, T); // store arrays in results struct
    
    for (int step = 0; step < steps; step++) { // runs simulation for all timesteps
        //std::cout << "Timestep: " << step << " T = " << T_desired << std::endl;

        // ignore neighborlist for now

        // Calculate equations of motion
        LangevinResults EOM = langevin_eom(pos, vel, energy, f, f1, bond_list, T_desired);

        // Make and break the bonds here
        make_break_bond(pos, T_desired, rxn_cutoff, nbond, bond_list, total_bond, 
                        make_count, break_count);
        
        // Get the results of the EOM
        std::vector<std::vector<double>> xi = pos;
        std::vector<std::vector<double>> vi = vel;
        double ei = EOM.energy;
        std::vector<std::vector<double>> fi = EOM.f1;

        // calculate total velocity squared
        double sumv2 = 0.0;
        for (const auto& v : vi) {
            sumv2 += v[0] * v[0] + v[1] * v[1];
        }

        // Save bond_list, position, velocities, energies, and temperatures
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
