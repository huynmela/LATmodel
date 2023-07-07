#ifndef INIT_H
#define INIT_H

#include <vector>

typedef struct InitResults{
    std::vector<std::vector<double>>& pos;
    std::vector<std::vector<double>>& vel;
    std::vector<std::vector<int>> neighborlist; 

    // Needs constructor to return results
    /*Logic for my reference:
    - InitResults struct with references as member variables.
    - When creating an instance of InitResults in init.cpp, default construct is implicitly called.
    - Since struct contains reference members, default constructor is deleted.
    - This is because references must be initialized upon construction*/
    InitResults(std::vector<std::vector<double>>& pos_,
        std::vector<std::vector<double>>& vel_,
        std::vector<std::vector<int>>& neighborlist_)
        : pos(pos_), vel(vel_), neighborlist(neighborlist_) {}
} InitResults;

// return type, indicates the function will return value of type InitResults
InitResults init(  std::vector<std::vector<double>>& pos, 
            std::vector<std::vector<double>>& vel,
            std::vector<std::vector<int>>& neighborlist,
            bool& neighborlist_updated);

#endif  // INIT_H
