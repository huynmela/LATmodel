/* ----------------------------------------------------------------------

---------------------------------------------------------------------- */
#include <cmath>
#include <random>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <iomanip>

#include "init.h"
#include "globals.h"

 InitResults init(  std::vector<std::vector<double>>& pos, 
                    std::vector<std::vector<double>>& vel) {
    InitResults initresults(pos, vel);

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

    // export initial seed
    if (save_seed) {
        std::ostringstream temp;
        temp << std::fixed << std::setprecision(3) << T_desired;
        std::string PATH_TO_RESULTS = "data/results/seed/";

        std::ofstream pos_init_seed(PATH_TO_RESULTS + "pos_init_seed.txt");
        std::ofstream vel_init_seed(PATH_TO_RESULTS + "vel_init_seed.txt");
        
        for (size_t i = 0; i < N; i++) {
            pos_init_seed << pos[i][0] << " " << pos[i][1] << "\n";
            vel_init_seed << vel[i][0] << " " << vel[i][1] << "\n";
        }
        pos_init_seed.close();
        vel_init_seed.close();
    }

    return initresults;
}