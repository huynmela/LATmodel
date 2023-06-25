#ifndef INIT_H
#define INIT_H

#include <vectors>

struct InitResults{
    std::vector<std::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
};

// return type, indicates the function will return value of type InitResults
InitResults init(  std::vector<std::vector<double>>& pos, 
            std::vector<std::vector<double>>& vel, 
            int lat_size, double length, double sigma);

#endif  // INIT_H
