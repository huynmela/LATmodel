#ifndef INIT_H
#define INIT_H

#include <vectors>

typedef struct init_results{
    std::vector<std::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
};

void init(  std::vector<std::vector<double>>& pos, 
            std::vector<std::vector<double>>& vel, 
            int lat_size, double length, double sigma);

#endif  // INIT_H
