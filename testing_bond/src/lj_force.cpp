/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <cmath>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <fstream>

#include "globals.h"
#include "lj_force.h"
#include "langevin_eom.h"

LJForceResults lj_force(
    std::vector<std::vector<double>>& forces,
    std::vector<std::vector<double>>& pos,
    std::vector<std::vector<int>>& bond_list) {

    double energy = 0.0;

    forces.assign(N, std::vector<double>(2, 0.0)); // initialize with all zeros

    LJForceResults ljforceresults(energy, forces);

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            if (i != j) {
                // Calculate the minimum image distance, subtract box length from x, y for periodic boundaries
                double xr = pos[i][0] - pos[j][0];
                xr = xr - length * round(xr / length);
                double yr = pos[i][1] - pos[j][1];
                yr = yr - length * round(yr / length);

                double r2 = xr * xr + yr * yr;
                double r = std::sqrt(r2);

                // Harmonic bond interactions
                if (bond_list[i][j] == 1) { // if value is 1, bond exists between particles i & j
                    double pre = bond_list[i][j] * (2.0 * kappa * (rmin - r)) / r; // harmonic bond potential
                    // add bond potential to forces vector
                    forces[i][0] += pre * xr;
                    forces[i][1] += pre * yr;
                    forces[j][0] -= pre * xr;
                    forces[j][1] -= pre * yr;

                    // apply forces in Newton's third law to ensure interaction is reciprocal
                    forces[j][0] += pre * xr;
                    forces[j][1] += pre * yr;
                    forces[i][0] -= pre * xr;
                    forces[i][1] -= pre * yr;
                }

                // WCA interactions
                if (r < (rcut)) {
                    double r2i = 1 / r2;
                    double r6i = std::pow(r2i, 3);
                    double ecut = 4.0 * (1.0 / std::pow(rcut, 12) - 1.0 / std::pow(rcut, 6));
                    double fx = 48.0 * r2i * r6i * (r6i - 0.5);

                    forces[i][0] += fx * xr;
                    forces[i][1] += fx * yr;
                    forces[j][0] -= fx * xr;
                    forces[j][1] -= fx * yr;

                    energy += 4 * r6i * (r6i - 1.0) - ecut;
                }
            }
        }
    }

    ljforceresults.forces = forces;
    ljforceresults.energy = energy;

    return ljforceresults;
}
