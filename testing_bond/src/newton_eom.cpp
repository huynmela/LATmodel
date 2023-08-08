/* ----------------------------------------------------------------------
Calculates the equations of motion using Newton's EOM with the velocity Verlet. 
Primary use of this script is to confirm neighbor list functionality as it 
does not introduce random variables.
---------------------------------------------------------------------- */
#include <cmath>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <fstream>

#include "lj_force.h"
#include "newton_eom.h"
#include "simulation.h"
#include "globals.h"

NewtonResults newton_eom(std::vector<std::vector<double>>& pos,
    std::vector<std::vector<double>>& vel,
    double& energy,
    std::vector<std::vector<double>>& f,
    std::vector<std::vector<double>>& f1,
    std::vector<std::vector<int>>& bond_list,
    double& T_desired) {

    NewtonResults newtonresults(pos, vel, energy, f1);
    
    f = lj_force(f, pos, bond_list).forces;
    
    for (int i = 0; i < N; i++) {
        
        // Update velocities at half step
        vel[i][0] += f[i][0] * delt / 2.0;
        vel[i][1] += f[i][1] * delt / 2.0;

        // Update positions at full step
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
    }

    // Update velocities at the next half step
    for (int m = 0; m < N; m++) {
        vel[m][0] += f1[m][0] * delt / 2.0;
        vel[m][1] += f1[m][1] * delt / 2.0;
    }

    // Store results in struct 
    newtonresults.energy = energy;
    newtonresults.pos = pos;
    newtonresults.vel = vel;
    newtonresults.f1 = f1;

    return newtonresults;
}
