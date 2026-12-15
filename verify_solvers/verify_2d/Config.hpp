#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <cmath>

namespace Config {
    const int Nx_points = 700;
    const int Ny_points = 700;
    const double T_total = 200e-9; // ~12.8 periods at 63.87 MHz (reaches steady state)
    const double x_start = 0.0;
    const double x_end = 0.8;
    const double y_start = 0.0;
    const double y_end = 0.8;

    // Physical constants
    const double c = 2.998e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;
    const double Z_0 = std::sqrt(mu_0 / eps_0);

    // Monochromatic RF excitation frequency (Larmor frequency at 1.5 T)
    const double freq = 63.87e6;

    // PML thickness (cells)
    const int L_pml = 16;
    const int R_pml = 16;

    // Homogeneous cylindrical phantom parameters (1.5 T reference tissue)
    const double R_phantom = 0.195;
    const double eps_r_tissue = 76.87;
    const double sigma_tissue = 0.48;
    const double rho_tissue = 1040.0;

    // Struct for Birdcage coil rungs
    struct Rung {
        int i;        // x-idx
        int j;        // y-idx
        double phase; // azimuthal phase
    };

    // Idealized Birdcage coil parameters
    const int rungs = 32;
    const double R_coil = 0.32;
    const double I_0 = 2.0;
}

#endif