/* ----------------------------------------------------------------------
Compile the source files (simulation.cpp and main.cpp) together to create an executable.
Example: g++ -o simulation simulation.cpp main.cpp
---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <gsl_multifit.h>
#include "matplotlibcpp.h"
    namespace plt = matplotlibcpp;

#include "simulation.h"

int main() {
    /* Define the system variables */
    double  tobs = 5.0; // observed time
    double  delt = 0.002; // timestep delta t

    int     lat_size = 17; // lattice cell size
    double  length = 20.0; // length of the box

    int     N = lat_size * lat_size; // total number of particles

    double  sigma = sqrt(0.45); // spread of the distribution
    double  T_desired = sigma * sigma; // desired temperature for Langevin thermostat

    double  friction_coef = 1.0; // friction coefficient for Langevin EOM

    double  sampling = 0.1; // var. for data collecting frequency
    int     tau = static_cast<int>(tobs / sampling); // var. for data collecting frequency
    int     steps = static_cast<int>(tobs / delt); // var. for data collecting frequency
    int     gamma = steps / 3; // var. for thermostat rescaling frequency
    int     insteps = static_cast<int>(tobs / sampling); // var. for data collecting frequency

    // Initialize the system
    std::vector<std::vector<double>> pos(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> vel(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> f(N, std::vector<double>(2, 0.0));
    std::vector<std::vector<double>> f1(N, std::vector<double>(2, 0.0));

    // Run the simulation
    Result result = simulation(pos, vel, f, f1, length);

    // Access the results
    std::vector<double> KE = result.KE;
    std::vector<double> PE = result.PE;
    std::vector<std::vector<std::vector<double>>> positions = result.positions;
    std::vector<std::vector<std::vector<double>>> velocities = result.velocities;
    std::vector<double> T = result.T;
    std::vector<double> VACF = result.VACF;

    /* Plotting/printing --------------------------------------------------*/

    // HISTOGRAM //
        // Extract velocities from the result
        std::vector<double> velocities_flat;
        for (const auto& v : velocities) {
            for (const auto& particle : v) {
                velocities_flat.push_back(std::sqrt(particle[0] * particle[0] + particle[1] * particle[1]));
            }
        }
        // Compute histogram
        int numBins = 100;
        std::vector<int> histogram;
        std::vector<double> binEdges;
        plt::hist(velocities_flat, numBins, histogram, binEdges, true, true);

        // Fit Gaussian to histogram using GSL
        const size_t numParams = 3; // Number of fitting parameters
        const gsl_multifit_nlinear_type* fitType = gsl_multifit_nlinear_trust;

        gsl_multifit_nlinear_workspace* workspace = gsl_multifit_nlinear_alloc(fitType, numBins - 1, numParams);
        gsl_multifit_nlinear_fdf fdf;

        gsl_vector* params = gsl_vector_alloc(numParams);
        gsl_vector_set(params, 0, 1.0); // Initial guess for ampl
        gsl_vector_set(params, 1, 0.0); // Initial guess for center
        gsl_vector_set(params, 2, 1.0); // Initial guess for width

        gsl_vector* f = gsl_vector_alloc(numBins - 1);
        gsl_matrix* cov = gsl_matrix_alloc(numParams, numParams);

        // Set up the fitting data
        FittingData fittingData{ binEdges, histogram };

        // Set up the function and Jacobian
        gsl_multifit_nlinear_fdf_init(&fdf, &residuals, nullptr, &fittingData);

        // Set the parameters, tolerances, and maximum iterations
        gsl_multifit_nlinear_fdf_set(fdf, params, 0.01, 0.01);

        // Perform the fit
        gsl_multifit_nlinear_driver(100, 0.01, 0.01, 0.1, nullptr, nullptr, nullptr, workspace);

        // Retrieve the fitted parameters
        double ampl = gsl_vector_get(params, 0);
        double center = gsl_vector_get(params, 1);
        double width = gsl_vector_get(params, 2);

        // Generate the Gaussian curve using the fitted parameters
        std::vector<double> curve(numBins);
        for (int i = 0; i < numBins; ++i) {
            double x = 0.5 * (binEdges[i] + binEdges[i + 1]);
            curve[i] = gaussian(x, ampl, center, width);
        }

        // Plot the histogram and fitted Gaussian curve
        plt::figure();
        plt::bar(binEdges, histogram, 1.0, true, true, "Simulation");
        plt::plot(binEdges, curve, "r--", "Maxwell-Boltzmann");
        plt::title("N: " + std::to_string(N) + ", Mean T: " + std::to_string(std::accumulate(T.begin(), T.end(), 0.0) / T.size()) + ", T set: " + std::to_string(sigma * sigma));
        plt::xlabel("Velocities");
        plt::ylabel("Probability density");
        plt::legend();

        // Show the plot
        plt::show();

        // Cleanup
        gsl_multifit_nlinear_free(workspace);
        gsl_vector_free(params);
        gsl_vector_free(f);
        gsl_matrix_free(cov);

    return 0;
}
