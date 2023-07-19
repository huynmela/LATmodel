/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include "update_neighborlist.h"
#include "globals.h"
#include <cmath>

void update_neighborlist(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<int>>& neighborlist,
    bool& neighborlist_updated) {

    // Update the neighbor list looking at all particle positions
    for (int i = 0; i < pos.size(); i++) {
        neighborlist[i].clear(); // Clear the neighbors of the i-th particle
        for (int j = i + 1; j < pos.size(); j++) {
                double xr = pos[i][0] - pos[j][0];
                xr = xr - length * round(xr / length); // Minimum image
                double yr = pos[i][1] - pos[j][1];
                yr = yr - length * round(yr / length); // Minimum image
                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);
                if (r <= (rcut + skin)) { // 
                    neighborlist[i].push_back(j);
                    neighborlist[j].push_back(i);

                }
            }
        }
    neighborlist_updated = false; // Set the flag to indicate update completed, return to false
}
