/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */

#include "init.h"
#include "globals.h"
#include "update_neighborlist.h"
#include <cmath>
#include <random>

 InitResults init(  std::vector<std::vector<double>>& pos, 
            std::vector<std::vector<double>>& vel,
            std::vector<std::vector<int>>& neighborlist,
            bool& neighborlist_updated,
            std::vector<std::vector<double>>& bond_list) {
    InitResults initresults(pos, vel, neighborlist, bond_list);

    int cells = length / lat_size;
    int x = 0;
    // initialize the positions and velocities
    for (int i = 0; i < lat_size; i++) {
        for (int j = 0; j < lat_size; j++) {
            pos[x][0] = i * cells;
            pos[x][1] = j * cells;
            std::random_device rd;
            std::mt19937 gen(rd());
            std::normal_distribution<> dis(0.0, sigma);
            vel[x][0] = dis(gen);
            vel[x][1] = dis(gen);
            
            x++;
        }
    }
    double sum_vel_x = 0.0;
    double sum_vel_y = 0.0;

    for (int i = 0; i < x; i++) {
        sum_vel_x += vel[i][0];
        sum_vel_y += vel[i][1];
    }

    double mean_vel_x = sum_vel_x / (x - 1);
    double mean_vel_y = sum_vel_y / (x - 1);

    for (int i = 0; i < x; i++) {
        vel[i][0] -= mean_vel_x;
        vel[i][1] -= mean_vel_y;
    }
    initresults.pos = pos;
    initresults.vel = vel;

    // initialize neighborlist
    update_neighborlist(pos, neighborlist, neighborlist_updated);
    initresults.neighborlist = neighborlist;

    // initialize bondlist
    bond_list.assign(N, std::vector<double>(N)); // 2D vector, size N, -1 indicate no bond

    return initresults;
}