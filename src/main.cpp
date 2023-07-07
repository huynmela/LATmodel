#include <iostream>
#include <fstream>
#include <vector>
#include <string>

#include "simulation.h"
#include "globals.h"
#include "init.h"

// Global variable declarations
double tobs = 5.0;    //50000.;                 // observed time
double delt = 0.002;  // 0.0001;                // timestep delta t

int lat_size = 17;                              // lattice cell size
double length = 20.0;                           // length of the box

int N = lat_size * lat_size;                    // total number of particles

double sigma = 0.67082039325; //sqrt(0.45);     // spread of the distribution
double T_desired = sigma * sigma;               // desired temperature for Langevin thermostat
double dE = 1.;                                 // bonding energy for 2grb2 to sos and 2 sos to lat
double kbond = 1.;                              // rate which controls timescale of the bonds
double beta = 1 / T_desired;                    // inverse temperature
double friction_coef = 1.0;                     // friction coefficient for Langevin EOM
double rc = std::pow(2, 1 / 6);                 // cutoff distance of forces

double sampling = 0.1;                          // var. for data collecting frequency
int tau = static_cast<int>(tobs / sampling);    // var. for data collecting frequency
int steps = static_cast<int>(tobs / delt);      // var. for data collecting frequency
//int gamma = steps / 3;                          // var. for thermostat rescaling frequency
int insteps = static_cast<int>(tobs / sampling);// var. for data collecting frequency

int main() {
    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> force_cur(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> force_next(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<int>> neighborlist(N, std::vector<int>());
    bool neighborlist_updated = true;
    double energy = 0;

    InitResults initial = init(pos, vel, neighborlist, neighborlist_updated);
    std::cout << "Starting simulation run...\n" << std::endl;
    // Run the simulation
    Result result = simulation(initial.pos, initial.vel, energy, force_cur, force_next, initial.neighborlist);
    std::cout << "Simulation completed.\n" << std::endl;
    // Access the results
    std::vector<double> KE = result.KE;
    std::vector<double> PE = result.PE;
    std::vector<std::vector<std::vector<double>>> positions = result.positions;
    std::vector<std::vector<std::vector<double>>> velocities = result.velocities;
    std::vector<double> T = result.T;

    // Export the simulation results
    std::ofstream keFile("data/results/KE.txt");
    std::ofstream peFile("data/results/PE.txt");
    std::ofstream tFile("data/results/T.txt");
    std::ofstream positionsFile("data/results/positions.txt");
    std::ofstream velocitiesFile("data/results/velocities.txt");

    std::cout << "Writing KE, PE, T, position, and velocity results..." << std::endl;

    // Write the results to the respective files
    for (size_t i = 0; i < KE.size(); i++) {
        keFile << KE[i] << "\n";
        peFile << PE[i] << "\n";

        tFile << T[i] << "\n";
    }

    // Write the position and velocity data to separate files
    for (size_t t = 0; t < positions.size(); t++) {
        for (size_t i = 0; i < N; i++) {
            // Write position data: (x, y)
            positionsFile << positions[t][i][0] << " " << positions[t][i][1] << std::endl;

            // Write velocity data: (vx, vy)
            velocitiesFile << velocities[t][i][0] << " " << velocities[t][i][1] << std::endl;
        }
    }

    std::cout << "Simulation results have been exported." << std::endl;
    // Close the files
    keFile.close();
    peFile.close();
    tFile.close();
    positionsFile.close();
    velocitiesFile.close();

    return 0;
}