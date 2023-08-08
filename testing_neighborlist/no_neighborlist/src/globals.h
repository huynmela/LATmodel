/* Contains all global variables needed to run*/

#ifndef GLOBALS_H
#define GLOBALS_H

#include <vector>

// TIME  + SAMPLING
extern double tobs;
extern double delt;
extern double sampling;
extern int tau;
extern int steps;
extern int insteps;
extern bool save_seed;

// BOX/LATTICE SIZING
extern int lat_size;
extern double length;

// PARTICLES
extern int N;

// ENERGETICS
extern double T_desired;
extern double sigma;
extern double beta;
extern double friction_coef;
extern double dE;

// KINETICS
extern std::vector<std::vector<double>> rc;
extern std::vector<int> nbond;
extern double kbond;
extern std::vector<double> nattmi;
extern std::vector<double> nattbi;
extern int nattm;
extern int nattb;
//extern std::vector<std::vector<double>> bond_list;


// FORCES
extern double rcut;
extern double rmin;
extern double kappa;
extern double skin;
//extern bool neighborlist_updated;

#endif