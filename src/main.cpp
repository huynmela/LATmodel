/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <sstream>

#include "simulation.h"
#include "globals.h"
#include "init.h"
#include "update_neighborlist.h"

// Options //
bool save_seed = false;                         // saves initial position and velocity seed
bool load_seed = true;                          // reads in an initialization

/* Global variable declarations */ 

    // TIME  + SAMPLING
double tobs = 20.;    //50000.;                // observed time
double delt = 0.002;  // 0.0001;                // timestep delta t
double sampling = 0.1;                          // var. for data collecting frequency
int tau = static_cast<int>(tobs / sampling);    // var. for data collecting frequency
int steps = static_cast<int>(tobs / delt);      // var. for data collecting frequency

    // BOX/LATTICE SIZING
int lat_size = 5;                              // lattice cell size
double length = 15;                            // length of the box

    // PARTICLES
int N = lat_size * lat_size;                    // total number of particles

    // ENERGETICS
double T_desired = 0.450;                       // desired temperature
double sigma = sqrt(T_desired);                 // spread of the distribution
double beta = 1 / T_desired;                    // inverse temperature
double friction_coef = 1.0;                     // friction coefficient for Langevin EOM
double dE = -1.;                                 // bonding energy for 2grb2 to sos and 2 sos to lat

    // KINETICS
std::vector<std::vector<double>> rc(N, std::vector<double>(N)); // reaction cutoff distance matrix
std::vector<std::vector<double>> bond_list(N, std::vector<double>(N));        // bond list matrix
std::vector<int> nbond(N, 0);                   // number of bonds per particle
double kbond = 1.;                              // rate which controls timescale of the bonds
std::vector<double> nattmi(N);                  // neighbor atom index for making bonds
std::vector<double> nattbi(N);                  // neighbor atom index for breaking bonds

    // FORCES
double rcut = std::pow(2, 1 / 6);               // cutoff distance of forces
double rmin = 1.5;                              // minimum length of the bond
double kappa = 80.0;                            // spring constant of the bond
double skin = 0.5;
bool neighborlist_updated = true;

int main() {
    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0));            // positions
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0));            // velocities
    std::vector<std::vector<double>> force_cur(N, std::vector<double>(2, 0.0));      // current forces
    std::vector<std::vector<double>> force_next(N, std::vector<double>(2, 0.0));// next forces
    std::vector<std::vector<int>> neighborlist;          // neighborlists
    // Resize neighborlist to accommodate the correct number of particles
    neighborlist.resize(N);                                     // start off by updating neighborlist
    
    double energy = 0;                                                          // initially no energy
    //

    // Set file path name
    std::ostringstream temp;
    temp << std::fixed << std::setprecision(3) << T_desired;
    std::string PATH_TO_RESULTS = "data/results/";

    std::cout << "Starting simulation run...\n" << std::endl;
    
    if (load_seed) {
        // Read the position and velocity data from files
        std::ifstream pos_seed_file(PATH_TO_RESULTS + "seed/pos_init_seed.txt");
        std::ifstream vel_seed_file(PATH_TO_RESULTS + "seed/vel_init_seed.txt");

        // Read the position and velocity data

        for (size_t i = 0; i < N; i++) {
            double x, y;
            pos_seed_file >> x >> y;
            pos[i][0] = x;
            pos[i][1] = y;

            double vx, vy;
            vel_seed_file >> vx >> vy;
            vel[i][0] = vx;
            vel[i][1] = vy;
        }
        pos_seed_file.close();
        vel_seed_file.close();
    }
    else {
        // Initialize the system and run simulation
        InitResults initial = init(pos, vel);
        pos = initial.pos;
        vel = initial.vel;
    }

    // initialize bondlist
    //bond_list.assign(N, std::vector<double>(N)); // 2D vector, size N, -1 indicate no bond

    // initialize neighborlist
    update_neighborlist(pos, neighborlist, neighborlist_updated);

    // Run the simulation
    Result result = simulation(pos, vel, energy, force_cur, force_next,
        neighborlist, neighborlist_updated);//, bond_list);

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
    // Close the files
    ke_file.close();
    pe_file.close();
    t_file.close();
    positions_file.close();
    velocities_file.close();
    
    std::cout << "Simulation results have been exported." << std::endl;

    return 0;
}