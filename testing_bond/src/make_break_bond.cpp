#include "globals.h"
#include <vector>
#include <random>
#include "make_break_bond.h"
#include <ctime>
#include <iostream>
#include <fstream>

double make_proposal, break_proposal, make_accept, break_accept,
        break_proposal_probability, make_proposal_probability,
        make_accept_probability, chance_break_num, break_accept_probability,
        xr, yr, r2, r;

int particle, k, alpha, chance_make_break, make_num, break_num;

// Function to initialize the random number generator
std::mt19937 get_rng_instance() {
    std::random_device rd;
    std::mt19937 rng(rd());
    return rng;
}

void make_break_bond(std::vector<std::vector<double>>& pos, double& T_desired,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<int>& nbond,
    std::vector<std::vector<int>>& bond_list,
    int& total_bond,
    std::vector<int>& make_count,
    std::vector<int>& break_count)
    {
    double pe = 0.0;
    double beta = 1. / T_desired;                    // inverse temperature
    // Initialize the random number generator
    std::mt19937 rng = get_rng_instance();
    //total_bond = 0; // counting up the total number of bonds in the whole timestep
    
    // Calculate rxn_cutoff
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            // Determine if particles i and j are within rxn distance
            xr = pos[i][0] - pos[j][0];
            xr = xr - length * round(xr / length);
            yr = pos[i][1] - pos[j][1];
            yr = yr - length * round(yr / length);

            r2 = xr * xr + yr * yr;
            r = sqrt(r2);

            // Set the element of rxn_cutoff matrix based on the cutoff
            if (r <= (rcut + skin)) {
                rxn_cutoff[i][j] = 1;
            }
            else {
                rxn_cutoff[i][j] = 0;
            }
        }
    }
    
    for (particle = 0; particle < N; particle++) { // Check all particles
        make_num = 0; // Number of potential neighbors to form a bond for particle
        break_num = 0; // Number of potential neighbors to break a bond for particle
        
        // Calculate the number of potential neighbors to form and break a bond
        for (k = 0; k < N; k++) { // Check each particle k
            // not bonded
            if (rxn_cutoff[particle][k] == 1 && bond_list[particle][k] == 0 &&
                k != particle && nbond[particle] < 3 && nbond[k] < 3)
            {
                make_count[make_num] = k; // Count particles not bonded to m with neighborlist
                make_num++; // Increment make count
                std::cout << " make_num: " << make_num << std::endl;
            }
            // bonded
            if (rxn_cutoff[particle][k] == 1 &&
                bond_list[particle][k] == 1 && k != particle)
            {
                break_count[break_num] = k; // Count particles bonded to m
                break_num++; // Increment break count
                std::cout << " break_num: " << break_num << std::endl;
            }
        }
        
        nbond[particle] = break_num; // Number of bonds for particle based on breakable count
        
        // Use rng for random number generation in the loop
        std::uniform_real_distribution<double> dist(0.0, 1.0);
        std::uniform_int_distribution<int> dist_int(0, make_num + break_num);
        
        chance_make_break = dist_int(rng); // Randomly pick an index for make/break
        //std::cout << " chance_make_break: " << chance_make_break << std::endl;
        
        // Total chances, 0 to total possibilities of making or breaking
        if (chance_make_break < make_num) {
            // Index for particle's bond with particle alpha
            alpha = make_count[chance_make_break];
            
            make_proposal = dist(rng);
            
            // Calculate the acceptance probability for bond formation
            make_proposal_probability = 1 - exp(-kbond * delt);
            
            //std::cout << " make_proposal: " << make_proposal << "\n" << " make_proposal_probability: " << make_proposal_probability << std::endl;
            
            if (make_proposal < make_proposal_probability && particle != alpha) {
                // Calculate potential energy and distances
                //periodic boundaries
                xr = pos[particle][0] - pos[alpha][0];
                xr = xr - length * round(xr / length);
                yr = pos[particle][1] - pos[alpha][1];
                yr = yr - length * round(yr / length);
                
                r2 = xr * xr + yr * yr;
                r = sqrt(r2);
                
                pe = kappa * ( r - rmin ) * ( r - rmin );
                // Accpetance criteria for bond with particle alpha
                make_accept = dist(rng);
                make_accept_probability = exp(-beta * (pe + dE));
                //std::cout << " make_accept: " << make_accept << "\n" << " make_accept_probability: " << make_accept_probability << std::endl;
                if (make_accept < make_accept_probability && particle != alpha) {
                    bond_list[particle][alpha] = 1; // particle and alpha now bonded!
                    bond_list[alpha][particle] = 1;
                    nbond[particle]++; // update number of bonds for particle
                    nbond[alpha]++; // update number of bonds for particle alpha
                }
            }
        }
            
        // Now let's see if we gotta break them!
        if (chance_make_break >= make_num && chance_make_break < (make_num + break_num) && particle != alpha) {
            
            // Bond breaking
            alpha = break_count[break_num]; // index of particle to break a bond with
            
            break_proposal = dist(rng);
            break_proposal_probability = 1 - exp(-kbond * delt);
            
            //std::cout << " break_proposal: " << break_proposal << "\n" << " break_proposal_probability: " << break_proposal_probability << std::endl;
            
            if (break_proposal < break_proposal_probability && particle != alpha) {
                
                // Calculate potential energy and distances
                //periodic boundaries
                xr = pos[particle][0] - pos[alpha][0];
                xr = xr - length * round(xr / length);
                yr = pos[particle][1] - pos[alpha][1];
                yr = yr - length * round(yr / length);
                
                r2 = xr * xr + yr * yr;
                r = sqrt(r2);
                
                double r2i = 1 / r2;
                double r6i = std::pow(r2i, 3);
                double ecut = 4.0 * (1.0 / std::pow(rcut, 12) - 1.0 / std::pow(rcut, 6));
                
                pe = 4 * r6i * (r6i - 1.0) - ecut;
                
                // Accept breakage
                break_accept = dist(rng); // Acceptance criteria
                break_accept_probability = exp(beta * (pe + dE));
                //std::cout << " break_accept: " << break_accept << "\n" << " break_accept_probability: " << break_accept_probability << " alpha: " << alpha<< std::endl;
                
                if (break_accept < break_accept_probability && particle != alpha) {
                    // Set bond to zero, they are no longer friends
                    bond_list[particle][alpha] = 0;
                    bond_list[alpha][particle] = 0;
                    nbond[particle]--;
                    nbond[alpha]--;
                }
            }
        }
        total_bond += nbond[particle]; // count up the number of bonds we've accumulated for each particle
        std::cout << "nbond[particle] value: " << nbond[particle] << std::endl;
        
    }
    std::cout << " total_bond: " << total_bond << std::endl;
}
