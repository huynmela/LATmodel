/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include "simulation.h"
#include "globals.h"
#include <fstream>
#include <string>
#include <iomanip>
#include "init.h"

// Function to write a vector to a file
template <typename T>
void writeVectorToFile(const std::vector<T>& vec, std::ofstream& file) {
    for (const auto& value : vec) {
        file << value << ",";
    }
    file << "\n";
}

// Function to write a 2D vector to a file
template <typename T>
void writeMatrixToFile(const std::vector<std::vector<T>>& matrix, std::ofstream& file) {
    for (const auto& row : matrix) {
        for (const auto& value : row) {
            file << value << ",";
        }
        file << "\n";
    }
}

int main() {
    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> f(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> f1(N, std::vector<double>(2, 0.0));
    double energy = 0;

    InitResults initial = init(pos, vel); // returns initial positions and random velocities of all particles


    // Run the simulation
    Result result = simulation(initial.pos, initial.vel, energy, f, f1);

    // Access the results
    std::vector<double> KE = result.KE;
    std::vector<double> PE = result.PE;
    std::vector<std::vector<std::vector<double>>> positions = result.positions;
    std::vector<std::vector<std::vector<double>>> velocities = result.velocities;
    std::vector<double> T = result.T;
    std::vector<double> VACF = result.VACF;

// Export the simulation results to a CSV file
    std::string filename = "simulation_results.csv";
    std::ofstream file(filename);

    // Write the header
    file << "KE,PE,T,VACF\n";

    // Write the results
    writeVectorToFile(KE, file);
    writeVectorToFile(PE, file);
    writeVectorToFile(T, file);
    writeVectorToFile(VACF, file);

    // Write the positions
    file << "x,y\n";
    writeMatrixToFile(positions, file);

    // Write the velocities
    file << "vx,vy\n";
    writeMatrixToFile(velocities, file);

    file.close();
    std::cout << "Simulation results have been exported to " << filename << std::endl;

    return 0;
}
