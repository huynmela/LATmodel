#include "globals.h"
#include <vector>
#include <random>
#include "make_break_bond.h"
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <ctime>

double pe, make_proposal, break_proposal, make_accept, break_accept;
int particle, k, alpha, chance_make_break;
std::vector<int> nbond(N);

void make_break_bond(std::vector<std::vector<double>>& pos,
    double& T_desired,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<std::vector<int>>& bond_list,
    int& step,
    double& total_bond,
    std::vector<double>& count_bond,
    gsl_rng* rng) {

    for (particle = 0; particle < N; particle++) { // Check all particles
        std::vector<int> make_count(N); // neighbor atom index for making bonds
        std::vector<int> break_count(N); // neighbor atom index for breaking bonds
        int make_num = 0; // Number of potential neighbors to form a bond
        int break_num = 0; // Number of potential neighbors to break a bond

        // Calculate the number of potential neighbors to form and break a bond
        for (k = 0; k < N; k++) { // Check each particle k
            // not bonded
            if (rxn_cutoff[particle][k] == 1 && bond_list[particle][k] == 0 &&
                k != particle && nbond[particle] < 3 &&
                nbond[k] < 3) {
                make_count[make_num] = k; // Count particles not bonded to m with neighborlist
                make_num++; // Increment make count
            }
            // bonded
            if (rxn_cutoff[particle][k] == 1 &&
                bond_list[particle][k] == 1 &&
                k != particle) {
                break_count[break_num] = k; // Count ssparticles bonded to m
                break_num++; // Increment break count
            }
        }
        fprintf(make_count, break_count);
        // Initialize alpha, make_proposal, and b
        int alpha = 0; // indices for breaking bond for chosen particles
        double make_proposal = 0.0;
        double make_accept = 0.0;

        int chance_make_break = int(gsl_ran_flat(rng, 0, make_num + break_num)); // The chance to make/break a bond

        nbond[particle] = break_num; // Number of bonds for particle based on breakable count

        // Total chances, 0 to total possibilities of making or breaking
        if (chance_make_break < make_num) {
            // Index for particle's bond with particle alpha
            alpha = int(make_count[int(chance_make_break)]);

            make_proposal = gsl_ran_flat(rng, 0, 1);

            // Calculate the acceptance probability for bond formation
            double make_proposal_probability = 1 - exp(-kbond * delt);

            if (make_proposal < make_proposal_probability) { 
                double xr = pos[particle][0] - pos[alpha][0]; // Min. image
                if (xr > length * 0.5)   { xr -= length; }
                else if (xr < (-length * 0.5))   { xr = length + xr; }

                double yr = pos[particle][1] - pos[alpha][1]; // Min. image
                if (yr > length * 0.5)   { yr -= length; }
                else if (yr < (-length * 0.5))   { yr = length + yr; }

                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);
                double pe = kappa * (r - rmin) * (r - rmin);

                // Accpetance criteria for bond with particle alpha
                make_accept = gsl_ran_flat(rng, 0, 1);
                double make_accept_probability = exp(-beta * (pe + dE));
                if (make_accept < make_accept_probability) {
                    bond_list[particle][alpha] = 1; // particle and alpha now bonded!
                    bond_list[alpha][particle] = 1;
                    nbond[particle]++; // update number of bonds for particle
                    nbond[alpha]++; // update nubmer of bonds for particle alpha
                }
            }
        }
        // Now let's see if we gotta break them!
        else if (chance_make_break >= make_num && chance_make_break < (make_num + break_num)) {
            // Bond breaking
            double chance_break_num = chance_make_break - make_num;
            alpha = break_count[chance_break_num]; 

            break_proposal = gsl_ran_flat(rng, 0, 1);
            double break_proposal_probability = 1 - exp(-beta * (pe + dE));
            if (break_proposal < break_proposal_probability) { 
                double xr = pos[particle][0] - pos[alpha][0]; // Min. image
                if (xr > length * 0.5) { xr -= length; }
                else if (xr < (-length * 0.5)) { xr = length + xr; }

                double yr = pos[particle][1] - pos[alpha][1]; // Min. image
                if (yr > length * 0.5) { yr -= length; }
                else if (yr < (-length * 0.5)) { yr = length + yr; }

                double r2 = xr * xr + yr * yr;
                double r = sqrt(r2);
                double pe = kappa * (r - rmin) * (r - rmin);

                // Accept breakage
                break_accept = gsl_ran_flat(rng, 0, 1); // Acceptance criteria
                double break_accept_probability = exp(beta * (pe + dE));

                if (break_accept < break_accept_probability) {
                    // Set bond to zero, they are no longer friends
                    bond_list[particle][alpha] = 0;
                    bond_list[alpha][particle] = 0;
                    nbond[particle]--;
                    nbond[alpha]--;
                }
            }
        }
        count_bond[step] += nbond[particle];
        total_bond += nbond[particle];
    }
}