#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <cmath>

namespace Config{
    const int N_points = 50;
    const double T_total = 1.5e-9; // time of simulation 
    const double x_start = 0.0;
    const double x_end = 1.0;
    const double c = 3e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;
    const double freq = 63.86e6; // 1.5 Tesla MRI frequency

    // const values for PML 
    const int L_pml = 10;
    const int R_pml = 10;
}


#endif