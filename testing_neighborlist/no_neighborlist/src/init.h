#ifndef INIT_H
#define INIT_H

#include <vector>

typedef struct InitResults{
    std::vector<std::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
    
    InitResults(std::vector<std::vector<double>>& pos_,
        std::vector<std::vector<double>>& vel_)
        : pos(pos_), vel(vel_) {}
} InitResults;

// return type, indicates the function will return value of type InitResults
InitResults init(  std::vector<std::vector<double>>& pos, 
            std::vector<std::vector<double>>& vel
);

#endif  // INIT_H
