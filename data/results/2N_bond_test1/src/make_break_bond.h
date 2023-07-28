/**/
#ifndef MAKE_BREAK_BOND_H
#define MAKE_BREAK_BOND_H

#include <vector>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>

void make_break_bond(std::vector<std::vector<double>>& pos,
    double& T_desired,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<std::vector<int>>& bond_list,
    int& step,
    double& total_bond,
    std::vector<double>& count_bond,
    gsl_rng* rng);

#endif // MAKE_BREAK_BOND_H