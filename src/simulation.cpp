/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>

#include "init.h"
#include "lj_force.h"
#include "langevin_eom.h"

#include "simulation.h"

#include "vacf.h"

/* Initialize the system */
InitResults initial = init(lat_size, length, sigma); // returns initial positions and random velocities of all particles
std::vector<std::vector<double>>& pos = initial.pos;
std::vector<std::vector<double>>& vel = initial.vel;

/* Run the simulation */
Result simulation(  std::vector<std::vector<double>>& pos,
                    std::vector<std::vector<double>>& vel, 
                    double& energy,
                    std::vector<std::vector<double>>& f,
                    std::vector<std::vector<double>>& f1) {

    /* Initialize results arrays, resizes according to tobs from main.cpp*/
    Result result; // results struct
    // 
    result.KE.resize(insteps - 0.1 * insteps);
    result.PE.resize(insteps - 0.1 * insteps);
    result.positions.resize(steps);
    result.velocities.resize(steps);
    result.T.resize(steps);
    result.VACF.resize(steps);

    // Start simulation
    int count = 0;

    for (int step = 0; step < steps; ++step) {
        // Calculate equations of motion using Langevin equations
        LangevinResults EOM = langevin_eom(
                                pos, vel, f, f1, length, friction_coef);
        
        // Get the results of the EOM
        std::vector<std::vector<double>> xi = EOM.pos;
        std::vector<std::vector<double>> vi = EOM.vel;
        double ei = EOM.energy;
        std::vector<std::vector<double>> fi = EOM.f1;
        
        double sumv2 = 0.0;
        for (const auto& v : vi) {
            sumv2 += v.x * v.x + v.y * v.y;
        }

        // Save data
        result.positions[step] = xi;
        result.velocities[step] = vi;
        result.T[step] = sumv2 / (2 * N);

        // Calculate VACF
        if (step > 0) {
            result.VACF = vacf_fft(result.velocities);
        }

        // Save energies
        if (step % tau == 0 && step > (0.1 * steps)) {
            result.PE[count] = ei;
            result.KE[count] = 0.5 * sumv2;
            count++;
        }

        vel = vi;
        pos = xi;
        f = f1;
        f1 = fi;
    }

    return result;
}