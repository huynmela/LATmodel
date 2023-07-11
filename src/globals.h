/* Contains all global variables needed to run*/

#ifndef GLOBALS_H
#define GLOBALS_H

#include <vector>

/* Define the system variables */
extern double tobs;
extern double delt;

extern int lat_size;
extern double length;

extern int N;

extern double sigma;
extern double T_desired;
extern double dE;
extern double kbond;
extern double friction_coef;
extern double rcut;
extern double rmin;
extern double kappa;

extern double beta;
extern std::vector<std::vector<double>> rc;
extern std::vector<int> nbond;
extern std::vector<double> nattmi;
extern std::vector<double> nattbi;
extern int nattm;
extern int nattb;
extern std::vector<std::vector<double>> bond_list;

extern double sampling;
extern int tau;
extern int steps;
extern int insteps;

#endif