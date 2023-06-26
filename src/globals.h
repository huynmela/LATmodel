/* Contains all global variables needed to run*/

#ifndef GLOBALS_H
#define GLOBALS_H

/* Define the system variables */
extern double tobs = 5.0;     // observed time
extern double delt = 0.002;   // timestep delta t

extern int lat_size = 17;     // lattice cell size
extern double length = 20.0;  // length of the box

extern int N = lat_size * lat_size;  // total number of particles

extern double sigma = 0.67082039325; //sqrt(0.45);    // spread of the distribution
extern double T_desired = sigma * sigma;              // desired temperature for Langevin thermostat

extern double friction_coef = 1.0;                    // friction coefficient for Langevin EOM

extern double sampling = 0.1;                         // var. for data collecting frequency
extern int tau = static_cast<int>(tobs / sampling);   // var. for data collecting frequency
extern int steps = static_cast<int>(tobs / delt);     // var. for data collecting frequency
extern int gamma = steps / 3;                         // var. for thermostat rescaling frequency
extern int insteps = static_cast<int>(tobs / sampling);// var. for data collecting frequency

#endif