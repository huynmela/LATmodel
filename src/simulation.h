#ifndef SIMULATION_H
#define SIMULATION_H

#include <vector>

struct Result {
    std::vector<double> KE; 
    std::vector<double> PE;
    std::vector<std::vector<std::vector<double>>> positions; // (timesteps, particles, dimensions)
    std::vector<std::vector<std::vector<double>>> velocities; // (timesteps, particles, dimensions)
    std::vector<double> T;
    std::vector<double> VACF;
};

Result simulation(  const std::vector<std::vector<double>>& pos,
                    const std::vector<std::vector<double>>& vel, 
                    double& energy,
                    const std::vector<std::vector<double>>& f,
                    const std::vector<std::vector<double>>& f1);

#endif
