/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include "globals.h"
#include "make_bond.h"
#include <vector>
#include <random>

void make_bond(std::vector<std::vector<double>>& pos, 
               std::vector<std::vector<int>>& neighborlist, 
               std::vector<std::vector<double>>& bond_list) {
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);

    for (int m = 0; m < N; m++) {
        int nattm = 0;
        std::vector<int> nattmi(3, -1); // max 3 possible bonds, initialized to -1 to indicate non-bonded pair
        for (int k = 0; k < N; k++) {
            if (rc[m][k] == 1 && bond_list[m][k] == -1 && k != m && nbond[m] < 4 && nbond[k] < 4) {
                nattmi[nattm] = k;
                nattm++;
            }
        }

        int npick = static_cast<int>(dis(gen) * nattm);
        if (npick < nattm) {
            int alpha = nattmi[npick];
            double m1 = dis(gen);
            if (m1 < (1 - exp(-kbond * delt))) {
                double xr = pos[m][0] - pos[alpha][0];
                xr = xr - length * round(xr / length); // Minimum image 
                double yr = pos[m][1] - pos[alpha][1];
                yr = yr - length * round(yr / length);
                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);

                double pe = kappa * (r - rmin) * (r - rmin);
                double b = dis(gen);

                if (b < exp(-beta * (pe + dE))) {
                    bond_list[m][alpha] = nbond[m]; // store bond index in bond_list
                    bond_list[alpha][m] = nbond[alpha];
                    nbond[m]++;
                    nbond[alpha]++;
                }
            }
        }
    }
}