/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include <iostream>
#include <vector>
#include <random>
#include <cmath>
#include <fstream>

#include "globals.h"

#include "init.h"
#include "lj_force.h"
#include "langevin_eom.h"

#include "simulation.h"

//#include "vacf.h" DEPRECATED

/* Run the simulation */
Result simulation(  std::vector<std::vector<double>>& pos,
                    std::vector<std::vector<double>>& vel, 
                    double& energy,
                    std::vector<std::vector<double>>& force_cur,
                    std::vector<std::vector<double>>& force_next) {

    /* Initialize results arrays, resizes according to tobs from main.cpp*/
    std::vector<double> KE(insteps - 0.1 * insteps);
    std::vector<double> PE(insteps - 0.1 * insteps);
    std::vector<std::vector<std::vector<double>>> positions(steps);
    std::vector<std::vector<std::vector<double>>> velocities(steps);
    std::vector<double> T(steps);
    //std::vector<double> VACF(steps);

    Result result(KE, PE, positions, velocities, T); //, VACF); // store arrays in results struct

    // Start simulation
    int count = 0;

    for (int step = 0; step < steps; ++step) { // runs simulation for all timesteps
        // Calculate equations of motion using Langevin equations
        LangevinResults EOM = langevin_eom(
                                pos, vel, energy, force_cur, force_next);
        
        // Get the results of the EOM
        std::vector<std::vector<double>> xi = EOM.pos;
        std::vector<std::vector<double>> vi = EOM.vel;
        double ei = EOM.energy;
        std::vector<std::vector<double>> fi = EOM.force;
        
        double sumv2 = 0.0;
        for (const auto& v : vi) {
            sumv2 += v[0] * v[0] + v[1] * v[1];
        }

        // Save position, velocities and temperatures
        result.positions[step] = xi;
        result.velocities[step] = vi;
        result.T[step] = sumv2 / (2 * N);

        // Calculate and save VACF DEPRECATED FROM ON-THE-FLY CALC
        //if (step > 0) {
        //    result.VACF = vacf_fft(result.velocities); 
        //}

        // Save energies
        if (step % tau == 0 && step > (0.1 * steps)) {
            result.PE[count] = ei;
            result.KE[count] = 0.5 * sumv2;
            count++;
        }

        vel = vi;
        pos = xi;
        force_cur = force_next;
        force_next = fi;
    }

    return result;
}