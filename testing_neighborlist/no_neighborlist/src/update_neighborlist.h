#ifndef UPDATE_NEIGHBORLIST_H
#define UPDATE_NEIGHBORLIST_H
#include <vector>

void update_neighborlist(std::vector<std::vector<double>>& pos,
						std::vector<std::vector<int>>& neighborlist,
						bool& neighborlist_updated);

#endif // UPDATE_NEIGHBORLIST_H