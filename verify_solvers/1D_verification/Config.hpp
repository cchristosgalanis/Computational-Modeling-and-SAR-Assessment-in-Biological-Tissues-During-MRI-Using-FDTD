#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <cmath>

namespace Config {
    const int N_points = 1500;
    const double T_total = 0.5e-6; // total simulation time (~32 periods at 63.87 MHz)
    const double x_start = 0.0;
    const double x_end = 1.0;
    const double c = 3e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;

    /*
        Constant parameters for 1D MRI verification in homogeneous tissue (1.5 T)
    */

    // Monochromatic RF excitation frequency (Larmor frequency at 1.5 T)
    const double freq = 63.87e6;

    // Const values for PML and empty space
    const int L_pml = 16;
    const int R_pml = 16;
    const int empty_space = 16;

    // Homogeneous tissue dielectric & physical properties at 63.87 MHz
    const double eps_r_tissue = 76.87;
    const double sigma_tissue = 0.48;
    const double rho_tissue = 1040.0;
}

#endif