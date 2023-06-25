#ifndef LANGEVIN_EOM_H
#define LANGEVIN_EOM_H

#include <vector>

struct LangevinResults{
    std::vector<stdL::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
    double& energy;
    std::vector<std::vector<double>>& f;
};

LangevinResults langevin_eom(  std::vector<stdL::vector<double>>& pos,
                    std::vector<std::vector<double>>& vel,
                    double& energy,
                    std::vector<std::vector<double>>& f,
                    std::vector<std::vector<double>>& f1,
                    double length, double friction_coef, double delt);

#endif // LANGEVIN_EOM_H