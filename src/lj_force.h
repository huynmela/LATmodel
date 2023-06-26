#ifndef LJ_FORCE_H
#define LJ_FORCE_H

#include <vector>

struct LJForceResults{
    std::vector<std::vector<double>>& forces;
    double& energy;
};

LJForceResults lj_force(std::vector<std::vector<double>>& forces, 
                const std::vector<std::vector<double>>& pos
                );

#endif  // LJ_FORCE_H