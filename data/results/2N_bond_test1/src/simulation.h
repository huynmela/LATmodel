#ifndef SIMULATION_H
#define SIMULATION_H

#include <vector>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>

typedef struct Result {
    std::vector<double> KE;
    std::vector<double> PE;
    std::vector<std::vector<std::vector<double>>> positions; // (timesteps, particles, dimensions)
    std::vector<std::vector<std::vector<double>>> velocities; // (timesteps, particles, dimensions)
    std::vector<double> T;
    std::vector<std::vector<int>> bond_list;

    Result(std::vector<double> KE_,
        std::vector<double> PE_,
        std::vector<std::vector<std::vector<double>>> positions_, // (timesteps, particles, dimensions)
        std::vector<std::vector<std::vector<double>>> velocities_, // (timesteps, particles, dimensions)
        std::vector<double> T_,
        std::vector<std::vector<int>> bond_list_)
        : KE(KE_), PE(PE_), positions(positions_), velocities(velocities_), T(T_), bond_list(bond_list_) {} //, VACF(VACF_) {} DEPRECATED
} Result;

Result simulation(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    std::vector<std::vector<int>>& bond_list, 
    double& T_desired, std::vector<std::vector<int>>& rxn_cutoff,
    double& total_bond,
    std::vector<double>& count_bond,
    gsl_rng* rng);

#endif