#ifndef LANGEVIN_EOM_H
#define LANGEVIN_EOM_H

#include <vector>

typedef struct LangevinResults{
    std::vector<std::vector<double>>& pos; // (timesteps, particles, [x, y])
    std::vector<std::vector<double>>& vel; // (timesteps, particles, [x, y])
    double& energy;
    std::vector<std::vector<double>>& f1; // (timesteps, particles, [x, y])

    LangevinResults(std::vector<std::vector<double>>& pos_,
        std::vector<std::vector<double>>& vel_,
        double& energy_,
        std::vector<std::vector<double>>& f1_)
        : pos(pos_), vel(vel_), energy(energy_), f1(f1_) {}
} LangevinResults;

LangevinResults langevin_eom(  std::vector<std::vector<double>>& pos,
                                std::vector<std::vector<double>>& vel,
                                double& energy,
                                std::vector<std::vector<double>>& f,
                                std::vector<std::vector<double>>& f1,
                                std::vector<std::vector<int>>& neighborlist, 
                                bool& neighborlist_updated//,
                                //std::vector<std::vector<double>>& bond_list
                                );

#endif // LANGEVIN_EOM_H