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
#include "newton_eom.h"

#include "simulation.h"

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
    std::vector<std::vector<double>>& f1) {//,
    //std::vector<std::vector<double>>& bond_list) {

    for (int step = 0; step < steps; step++) { // runs simulation for all timesteps
        std::cout << "Timestep: " << step << std::endl;

        // Calculate equations of motion using Langevin equations
        //LangevinResults EOM = langevin_eom(pos, vel, energy, f, f1, neighborlist, neighborlist_updated);//, bond_list);
        NewtonResults EOM = newton_eom(pos, vel, energy, f, f1);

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