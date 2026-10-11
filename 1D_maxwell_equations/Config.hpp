#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <cmath>

namespace Config{
    const int N_points = 1000;
    const double T_total = 2e-9; // time of simulation 
    const double x_start = 0.0;
    const double x_end = 1.0;
    const double c = 3e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;

    // parameters for creating each RF pulse 
    const double freq = 2.5e9; // frequency
    const double BW = 2e9; // bandwidth

    // const values for PML 

    /* 
        or we can set depth of PML layers to 10
    */
    const int L_pml = 16;
    const int R_pml = 16;
}


#endif