#include "newton_eom.h"
#include "lj_force.h"

void newton_eom(std::vector<std::vector<double>>& pos, 
                std::vector<std::vector<double>>& vel, 
                double& energy, 
                std::vector<std::vector<double>>& f, 
                std::vector<std::vector<double>>& f1, 
                double length, double delt) {

    f = force_calc(length, f, pos);

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f[i][0] * delt / 2.0;
        vel[i][1] += f[i][1] * delt / 2.0;
        pos[i][0] += vel[i][0] * delt;
        pos[i][1] += vel[i][1] * delt;
    }

    f1 = force_calc(length, f1, pos);

    for (int i = 0; i < pos.size(); i++) {
        vel[i][0] += f1[i][0] * delt / 2.0;
        vel[i][1] += f1[i][1] * delt / 2.0;
    }

    energy = f1[0][1];
}
