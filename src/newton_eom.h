#ifndef NEWTON_EOM_H
#define NEWTON_EOM_H

#include <vector>

struct NewtonResults{
    std::vector<stdL::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
    double& energy;
    std::vector<std::vector<double>>& f;
};

NewtonResults newton_eom(std::vector<std::vector<double>>& pos, 
                std::vector<std::vector<double>>& vel, 
                double& energy, 
                std::vector<std::vector<double>>& f, 
                std::vector<std::vector<double>>& f1, 
                double length, double delt);

#endif  // NEWTON_EOM_H
