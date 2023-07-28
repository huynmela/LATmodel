/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <sstream>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <ctime>

#include "simulation.h"
#include "globals.h"
/* Global variable declarations */

    // TIME  + SAMPLING
double tobs = 5.;    //50000.;                // observed time
double delt = 0.001;  // 0.0001;                // timestep delta t
double sampling = 0.1;                          // var. for data collecting frequency
int tau = static_cast<int>(tobs / sampling);    // var. for data collecting frequency
int steps = static_cast<int>(tobs / delt);      // var. for data collecting frequency

// BOX/LATTICE SIZING
int lat_size = 1;                              // lattice cell size
double length = 5;                            // length of the box

// PARTICLES
int N = 2;                    // total number of particles

// ENERGETICS
double friction_coef = 1.0;                     // friction coefficient for Langevin EOM
double dE = -1.;                                 // bonding energy for 2grb2 to sos and 2 sos to lat
double beta;
double sigma;

// KINETICS
double kbond = 1.;                              // rate which controls timescale of the bonds
std::vector<std::vector<int>> rxn_cutoff(N, std::vector<int>(N)); // tracks range of particles matrix

// FORCES
double rcut = std::pow(2, 1 / 6);               // cutoff distance of forces, LJ
double rmin = 1.5;                              // minimum slength of the bond
double kappa = 80.0;                            // spring constant of the bond
double skin = 0.5;

// Random number generator setup
gsl_rng* rng = nullptr;

// Initialize the random number generator
void init_rng() {
    gsl_rng_env_setup();
    rng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(rng, time(NULL));
}

// Free the random number generator at the end of the program
void free_rng() {
    gsl_rng_free(rng);
}

int main() {
    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0)); // positions
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0)); // velocities
    pos[0] = { 0.0, 0.0 }; // Set the position of particle 1
    pos[1] = { 1.5, 0.0 }; // Set the position of particle 2

    std::vector<std::vector<double>> force_cur(N, std::vector<double>(2, 0.0)); // current forces
    std::vector<std::vector<double>> force_next(N, std::vector<double>(2, 0.0)); // next forces
    double energy = 0; // initially no energy

    // Define the temperature range to explore
    double T_start = 0.01;
    double T_end = 1.0;
    double T_step = 0.2475;

    std::cout << "Starting simulation run...\n" << std::endl;

    // Initialize the random number generator for full program
    init_rng();

    // Loop over different temperatures
    for (double T_desired = T_start; T_desired <= T_end; T_desired += T_step) {
        sigma = sqrt(T_desired);                 // spread of the distribution
        beta = 1 / T_desired;                    // inverse temperature

        // Set file path name
        std::ostringstream temp;
        temp << std::fixed << std::setprecision(3) << T_desired;
        std::string PATH_TO_RESULTS = "data/results/";

        // Initial bond between the two particles
        
        std::vector<std::vector<int>> bond_list(N, std::vector<int>(N)); // Initialize bond_list for each temperature
        bond_list[0][1] = 1;
        bond_list[1][0] = 1;


        // bond counting
        double total_bond = 0; // counting all the bonds made
        std::vector<double> count_bond(steps); // counting number of bonds step

        // Run the simulation
        Result result = simulation(pos, vel, energy, force_cur,
            force_next, bond_list, T_desired, rxn_cutoff, total_bond, count_bond, rng);

        // Access the results
        std::vector<double> KE = result.KE;
        std::vector<double> PE = result.PE;
        std::vector<std::vector<std::vector<double>>> positions = result.positions;
        std::vector<std::vector<std::vector<double>>> velocities = result.velocities;
        std::vector<double> T = result.T;

        std::cout << "Simulation completed.\n" << std::endl;
        // Open simulation results files
        std::ofstream ke_file(PATH_TO_RESULTS + temp.str() + "_KE.txt");
        std::ofstream pe_file(PATH_TO_RESULTS + temp.str() + "_PE.txt");
        std::ofstream t_file(PATH_TO_RESULTS + temp.str() + "_T.txt");
        std::ofstream positions_file(PATH_TO_RESULTS + temp.str() + "_positions.txt");
        std::ofstream velocities_file(PATH_TO_RESULTS + temp.str() + "_velocities.txt");
        std::ofstream avg_bond_file(PATH_TO_RESULTS + temp.str() + "_avg_bonds.txt");

        std::cout << "Writing KE, PE, T, position, and velocity results..." << std::endl;

        // Write the results to the respective files
        for (size_t i = 0; i < T.size(); i++) {
            ke_file << KE[i] << "\n";
            pe_file << PE[i] << "\n";
            t_file << T[i] << "\n";
        }

        // Write the position and velocity data to separate files
        for (size_t t = 0; t < positions.size(); t++) {
            for (size_t i = 0; i < N; i++) {
                // Write position data: (x, y)
                positions_file << positions[t][i][0] << " " << positions[t][i][1] << std::endl;

                // Write velocity data: (vx, vy)
                velocities_file << velocities[t][i][0] << " " << velocities[t][i][1] << std::endl;
            }
        }
        // Calculate and collect the average number of bonds <n>
        double avg_bonds = total_bond / static_cast<double>(steps * N);

        // Write the average number of bonds to the file
        avg_bond_file << T_desired << " " << avg_bonds << std::endl;

        // Close the files
        ke_file.close();
        pe_file.close();
        t_file.close();
        positions_file.close();
        velocities_file.close();
        avg_bond_file.close();

        std::cout << "Simulation T=" << T_desired << " results have been exported." << std::endl;
    }
    // Free the random number generator at the end of the program
    free_rng();
    return 0;
}