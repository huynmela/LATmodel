/**/
#ifndef MAKE_BREAK_BOND_H
#define MAKE_BREAK_BOND_H

#include <vector> 

void make_break_bond(std::vector<std::vector<double> >& pos,
    double& T_desired,
    std::vector<std::vector<int>>& rxn_cutoff,
    std::vector<int>& nbond,
    std::vector<std::vector<int>>& bond_list,
    int& total_bond,
    std::vector<int>& make_count,
    std::vector<int>& break_count);

#endif // MAKE_BREAK_BOND_H
