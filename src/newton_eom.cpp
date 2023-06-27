/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include "lj_force.h"
#include "newton_eom.h"
#include "simulation.h"
#include "globals.h"

NewtonResults newton_eom(std::vector<std::vector<double>>& pos, 
                std::vector<std::vector<double>>& vel, 
                double& energy, 
                std::vector<std::vector<double>>& f, 
                std::vector<std::vector<double>>& f1) {
    NewtonResults newtonresults(pos, vel, energy, f1);
    
    f = lj_force(f, pos).forces;

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f[i][0] * delt / 2.0;
        vel[i][1] += f[i][1] * delt / 2.0;
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
    }

    f1 = lj_force(f1, pos).forces;

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f1[i][0] * delt / 2.0;
        vel[i][1] += f1[i][1] * delt / 2.0;
    }

    newtonresults.energy = energy;
    newtonresults.pos = pos;
    newtonresults.vel = vel;
    newtonresults.f1 = f1;

    return newtonresults;
}
