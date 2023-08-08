/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <sstream>
#include <ctime>
#include <random>

#include "simulation.h"
#include "globals.h"
#include "langevin_eom.h"
#include "lj_force.h"
#include "make_break_bond.h"

/* Global variable declarations */

    // TIME  + SAMPLING
double tobs =20.;    //50000.;                // observed time
double delt = 0.001;  // 0.0001;                // timestep delta t
double sampling = 0.1;                          // var. for data collecting frequency
int tau = static_cast<int>(tobs / sampling);    // var. for data collecting frequency
int steps = static_cast<int>(tobs / delt);      // var. for data collecting frequency

// BOX/LATTICE SIZING
int lat_size = 2;                              // lattice cell size
double length = 2.;                            // length of the box

// PARTICLES
int N = 2;                    // total number of particles

// ENERGETICS
double friction_coef = 1.0;                     // friction coefficient for Langevin EOM
double dE =0.;                                 // bonding energy for 2grb2 to sos and 2 sos to lat

// KINETICS
double kbond = 500.;                              // rate which controls timescale of the bonds

// FORCES
double rcut = std::pow(2, 1 / 6);               // cutoff distance of forces, LJ
double rmin = 1.5;                              // minimum length of the bond
double kappa = 80.0;                            // spring constant of the bond
double skin = 0.5;

int main() {
    // Define the temperature range to explore
    double T_start = 0.0;
    double T_end = 20.0;
    double T_step = 1.0;

    std::cout << "Starting simulation run...\n" << std::endl;

    // Loop over different temperatures
    for (double T_desired = T_start; T_desired <= T_end; T_desired += T_step) {
        // Initialize the system
        std::vector<std::vector<double> > pos(N, std::vector<double>(2, 0.0)); // positions
        std::vector<std::vector<double> > vel(N, std::vector<double>(2, 0.0)); // velocities
        pos[0] = { 0.5, 0.5 }; // Set the position of particle 1
        pos[1] = { 1.5, 1.0 }; // Set the position of particle 2

        std::vector<std::vector<double> > force_cur(N, std::vector<double>(2, 0.0)); // current forces
        std::vector<std::vector<double> > force_next(N, std::vector<double>(2, 0.0)); // next forces

        double sigma = sqrt(T_desired); // spread of the distribution
        double energy = 0; // initially no energy
        // Set file path name
        std::ostringstream temp;
        temp << std::fixed << std::setprecision(3) << T_desired;
        std::string PATH_TO_RESULTS = "/mnt/c/Users/mel/Desktop/LAT/data/results/2N_bond_test1/data/results/";

        // Initial bond between the two particles
        std::vector<int> nbond(N); // tracks # bonds for each particle per step.
        std::vector<std::vector<int> > bond_list(N, std::vector<int>(N)); // tracks if a bond exists between two particles or not. 
        std::vector<std::vector<int> > rxn_cutoff(N, std::vector<int>(N)); // tracks if particles are capable of forming a bond (0 or 1)
        std::vector<int> make_count(N); // neighbor atom index for making bonds
        std::vector<int> break_count(N); // neighbor atom index for breaking bonds

        // Start them off as bonded! Implies they are definitely within rcutoff
        bond_list[0][1] = 1;
        bond_list[1][0] = 1;
        nbond[0] = 1;
        nbond[1] = 1;
        rxn_cutoff[0][1] = 1;
        rxn_cutoff[1][0] = 1;

        // bond counting
        int total_bond = 1; // counting all the bonds made
        
        // Run the simulation
            // tracking at each timestep:
        Result result = simulation(pos, vel, energy, force_cur, force_next,
            T_desired, rxn_cutoff, nbond, bond_list, total_bond, make_count, break_count);

        // Access the results
        std::vector<double> KE = result.KE;
        std::vector<double> PE = result.PE;
        std::vector<std::vector<std::vector<double> > > positions = result.positions;
        std::vector<std::vector<std::vector<double> > > velocities = result.velocities;
        std::vector<double> T = result.T;

        std::cout << "Simulation completed.\n" << std::endl;
        // Open simulation results files
        //std::ofstream ke_file(PATH_TO_RESULTS + temp.str() + "_KE.txt");
        //std::ofstream pe_file(PATH_TO_RESULTS + temp.str() + "_PE.txt");
        //std::ofstream t_file(PATH_TO_RESULTS + temp.str() + "_T.txt");
        //std::ofstream positions_file(PATH_TO_RESULTS + temp.str() + "_positions.txt");
        //std::ofstream velocities_file(PATH_TO_RESULTS + temp.str() + "_velocities.txt");
        std::ofstream avg_bond_file(PATH_TO_RESULTS + temp.str() + "_avg_bonds.txt");

        std::cout << "Writing KE, PE, T, position, and velocity results..." << std::endl;

        // Write the results to the respective files
//        for (size_t i = 0; i < T.size(); i++) {
//            ke_file << KE[i] << "\n";
//            pe_file << PE[i] << "\n";
//            t_file << T[i] << "\n";
//        }

        // Write the position and velocity data to separate files
//        for (size_t t = 0; t < positions.size(); t++) {
//            for (size_t i = 0; i < N; i++) {
//                // Write position data: (x, y)
//                positions_file << positions[t][i][0] << " " << positions[t][i][1] << std::endl;

//                // Write velocity data: (vx, vy)
//                velocities_file << velocities[t][i][0] << " " << velocities[t][i][1] << std::endl;
//            }
//        }
        // Calculate and collect the average number of bonds <n>
        double avg_bonds = total_bond * 1.0 / (steps*N);
        std::cout << "avg: " << avg_bonds << std::endl;
        // Write the average number of bonds to the file
        avg_bond_file << T_desired << " " << avg_bonds << std::endl;

        // Close the files
//        ke_file.close();
//        pe_file.close();
//        t_file.close();
//        positions_file.close();
//        velocities_file.close();
        avg_bond_file.close();

        std::cout << "Simulation T=" << T_desired << " results have been exported." << std::endl;
    }
    return 0;
}
