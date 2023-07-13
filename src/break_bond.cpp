/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include "globals.h"
#include "break_bond.h"
#include <vector>
#include <random>

void break_bond(std::vector<std::vector<double>>& pos,
                std::vector<std::vector<int>>& neighborlist,
                std::vector<std::vector<double>>& bond_list) {
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);

    for (int m = 0; m < N; m++) {
        int nattb = 0;
        std::vector<int> nattbi(3, -1); // max 3 possible bonds, initialized to -1
        for (int k = 0; k < N; k++) {
            if (rc[m][k] == 1 && bond_list[m][k] >= 0 && k != m) {
                nattbi[nattb] = k;
                nattb++;
            }
        }

        int npick = static_cast<int>(dis(gen) * nattb);
        if (npick >= 0 && npick < nattb) {
            int alpha = nattbi[npick];
            double m1 = dis(gen);
            if (m1 < (1 - exp(-kbond * delt))) {
                double xr = pos[m][0] - pos[alpha][0]; // Minimum image
                xr = xr - length * round(xr / length);
                double yr = pos[m][1] - pos[alpha][1]; 
                yr = yr - length * round(yr / length); // Minimum image
                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);
                double pe = kappa * (r - rmin) * (r - rmin);
                double b = dis(gen);

                if (b < exp(+beta * (pe + dE))) {
                    bond_list[m][alpha] = -1; // reset bond status to -1
                    bond_list[alpha][m] = -1;
                    nbond[m]--;
                    nbond[alpha]--;
                }
            }
        }
    }
}