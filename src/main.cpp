#include <iostream>
#include <fstream>
#include <vector>
#include "simulation.h"
#include "globals.h"
#include "init.h"

// Global variable declarations
double tobs = 5.0;                              // observed time
double delt = 0.002;                            // timestep delta t

int lat_size = 17;                              // lattice cell size
double length = 20.0;                           // length of the box

int N = lat_size * lat_size;                    // total number of particles

double sigma = 0.67082039325; //sqrt(0.45);     // spread of the distribution
double T_desired = sigma * sigma;               // desired temperature for Langevin thermostat

double friction_coef = 1.0;                     // friction coefficient for Langevin EOM

double sampling = 0.1;                          // var. for data collecting frequency
int tau = static_cast<int>(tobs / sampling);    // var. for data collecting frequency
int steps = static_cast<int>(tobs / delt);      // var. for data collecting frequency
int gamma = steps / 3;                          // var. for thermostat rescaling frequency
int insteps = static_cast<int>(tobs / sampling);// var. for data collecting frequency


int main() {
    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> force_cur(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> force_next(N, std::vector<double>(2, 0.0));
    double energy = 0;

    InitResults initial = init(pos, vel);
    std::cout << "Starting simulation run...\n" << std::endl;
    // Run the simulation
    Result result = simulation(initial.pos, initial.vel, energy, force_cur, force_next);
    std::cout << "Simulation completed.\n" << std::endl;
    // Access the results
    std::vector<double> KE = result.KE;
    std::vector<double> PE = result.PE;
    std::vector<std::vector<std::vector<double>>> positions = result.positions;
    std::vector<std::vector<std::vector<double>>> velocities = result.velocities;
    std::vector<double> T = result.T;
    //std::vector<double> VACF = result.VACF; DEPRECATED

    // Export the simulation results to CSV files
    std::ofstream keFile("KE.csv");
    std::ofstream peFile("PE.csv");
    std::ofstream tFile("T.csv");
    // std::ofstream vacfFile("VACF.csv"); DEPRECATED
    std::ofstream positionsFile("positions.csv");
    std::ofstream velocitiesFile("velocities.csv");

    std::cout << "Writing KE, PE, T, position, and velocity results..." << std::endl;
    // Write the results to the respective files
    for (size_t i = 0; i < KE.size(); i++) {
        keFile << KE[i] << "\n";
        peFile << PE[i] << "\n";
        tFile << T[i] << "\n";
        //vacfFile << VACF[i] << "\n"; DEPRECATED
    }

    // Write the positions
    for (const auto& frame : positions) {
        for (const auto& particle : frame) {
            positionsFile << particle[0] << "," << particle[1] << ",";
        }
        positionsFile << "\n";
    }

    // Write the velocities
    for (const auto& frame : velocities) {
        for (const auto& particle : frame) {
            velocitiesFile << particle[0] << "," << particle[1] << ",";
        }
        velocitiesFile << "\n";
    }
    std::cout << "Simulation results have been exported to CSV files." << std::endl;
    // Close the files
    keFile.close();
    peFile.close();
    tFile.close();
    //vacfFile.close(); DEPRECATED
    positionsFile.close();
    velocitiesFile.close();


    return 0;
}