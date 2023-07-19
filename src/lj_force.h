/**/
#ifndef LJ_FORCE_H
#define LJ_FORCE_H

#include <vector>

typedef struct LJForceResults{
    double& energy;
    std::vector<std::vector<double>>& forces;
    

    LJForceResults(double& energy_,
        std::vector<std::vector<double>>& forces_)
        : energy(energy_), forces(forces_) {}
} LJForceResults;

LJForceResults lj_force(std::vector<std::vector<double>>& forces, 
                        std::vector<std::vector<double>>& pos,
                        std::vector<std::vector<int>>& neighborlist//,
                        //std::vector<std::vector<double>>& bond_list
                );

#endif  // LJ_FORCE_H