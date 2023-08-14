/* Contains all global variables needed to run*/
#pragma once
#ifndef GLOBALS_H
#define GLOBALS_H

#include <vector>

// TIME  + SAMPLING
extern double tobs, delt, sampling;
extern int tau, steps, insteps;
extern bool save_seed, load_seed;

// BOX/LATTICE SIZING
extern int lat_size;
extern double length;

// PARTICLES
extern int N;

// ENERGETICS
extern double sigma, beta, friction_coef, dE, T_desired;

// KINETICS
extern double kbond, avg_bonds;
extern int total_bond, bond_counts;

// FORCES
extern double rcut, rmin, kappa, skin;

#endif
