/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <ctime>

#include "globals.h"
#include "lj_force.h"
#include "langevin_eom.h"
#include "newton_eom.h"
#include "make_break_bond.h"

#include "simulation.h"

Result simulation(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    std::vector<std::vector<int>>& bond_list,
    double& T_desired, std::vector<std::vector<int>>& rxn_cutoff,
    double& total_bond, std::vector<double>& count_bond,
    gsl_rng* rng
) {

    /* Initialize results arrays, resizes according to tobs*/
    std::vector<double> KE(steps);
    std::vector<double> PE(steps);
    std::vector<std::vector<std::vector<double>>> positions(steps);
    std::vector<std::vector<std::vector<double>>> velocities(steps);
    std::vector<double> T(steps);

    Result result(KE, PE, positions, velocities, T, bond_list); // store arrays in results struct

    for (int step = 0; step < steps; step++) { // runs simulation for all timesteps
        std::cout << "Timestep: " << step << " T = " << T_desired << std::endl;

        // Calculate rxn_cutoff
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                // Determine if particles i and j are within rv of each other
                double xr = pos[i][0] - pos[j][0];
                if (xr > length * 0.5) { xr -= length; }
                else if (xr < (-length * 0.5)) { xr = length + xr; }

                double yr = pos[i][1] - pos[j][1];
                if (yr > length * 0.5) { yr -= length; }
                else if (yr < (-length * 0.5)) { yr = length + yr; }

                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);

                // Set the element of rxn_cutoff matrix based on the cutoff distances
                if (r <= (rcut + skin)) {
                    rxn_cutoff[i][j] = 1;
                }
                else {
                    rxn_cutoff[i][j] = 0;
                }
            }
        }

        // Calculate equations of motion
        LangevinResults EOM = langevin_eom(pos, vel, energy, f, f1, bond_list, T_desired);

        // Make and break the bonds here
        make_break_bond(pos, T_desired, rxn_cutoff, bond_list, step, total_bond, count_bond, rng);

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
        result.bond_list = bond_list;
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