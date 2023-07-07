/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include "globals.h"
#include "lj_force.h"
#include "langevin_eom.h"
#include "newton_eom.h"
#include <cmath>
#include "update_neighborlist.h"

LJForceResults lj_force(
                std::vector<std::vector<double>>& forces, 
                std::vector<std::vector<double>>& pos,
                std::vector<std::vector<int>>& neighborlist) {

    double energy = 0.0;

    forces.assign(N, std::vector<double>(2, 0.0)); // initialize with all zeros

    LJForceResults ljforceresults(energy, forces);

    for (int i = 0; i < N; i++) {
        for (int j : neighborlist[i]) {
            double xr = pos[i][0] - pos[j][0];
            xr = xr - length * round(xr / length);
            double yr = pos[i][1] - pos[j][1];
            yr = yr - length * round(yr / length);

            double r2 = xr * xr + yr * yr;
            double r = std::sqrt(r2);

            if (r < rc && r2 > 0.0) {
                double r2i = 1 / r2;
                double r6i = std::pow(r2i, 3);
                double fx = 48.0 * r2i * r6i * (r6i - 0.5);

                forces[i][0] += fx * xr;
                forces[i][1] += fx * yr;
                forces[j][0] -= fx * xr;
                forces[j][1] -= fx * yr;

                double ecut = 4.0 * (1.0 / std::pow(rc, 12) - 1.0 / std::pow(rc, 6));
                energy += 4 * r6i * (r6i - 1.0) - ecut;
            }
        }
    }

ljforceresults.forces = forces;
ljforceresults.energy = energy;

return ljforceresults;
}