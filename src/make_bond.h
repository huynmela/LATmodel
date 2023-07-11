/**/
#ifndef MAKE_BOND_H
#define MAKE_BOND_H

#include <vector>

void make_bond(std::vector<std::vector<double>>& pos, 
			   std::vector<std::vector<int>>& neighborlist, 
			   std::vector<std::vector<double>>& bond_list);

#endif // MAKE_BOND_H