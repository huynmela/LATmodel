#ifndef LJ_FORCE_H
#define LJ_FORCE_H

#include <vector>

struct LJForceResults{
    std::vector<std::vector<double>>& forces;
    double& energy;
};

LJForceResults lj_force(  double length, 
                std::vector<std::vector<double>>& forces, 
                const std::vector<std::vector<double>>& pos, 
                double rc, 
                double& energy);

#endif  // LJ_FORCE_H