#ifndef CONFIG_HPP
#define CONFIG_HPP

#include <cmath>

namespace Config{
    const int N_points = 1500;
    const double T_total = 4.0e-6; // time of simulation 
    const double x_start = 0.0;
    const double x_end = 1.0;
    const double c = 3e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;

    /*
        constant parameters for 1D MRI simulation for constant dielectric 1.5 Τ
    */

    // parameters for creating each RF pulse 
    const double freq = 64e6; // frequency
    const double BW = 2e6; // bandwidth

    // const values for PML 
    const int L_pml = 16;
    const int R_pml = 16;
    const int empty_space = 16; 

    // const values for each phantom domain | skin -> fat -> muscle -> fat -> skin
    const int L_skin = 5;
    const int R_skin = 5;
    const int L_fat = 25;
    const int R_fat = 25;
    const int muscle = N_points - (L_skin + R_skin + L_fat + R_fat);

   // parameters for 1.5 Tesla simulation to 63.87 MHz Larmor frequency
   // dielectric const values
   const double eps_r_skin = (65.0 + 75.0) / 2.0;
   const double eps_r_fat = (7.5 + 11.0) / 2.0;
   const double eps_r_muscle = (70.0+75.0) / 2.0;

   // conductance const values
   const double sigma_skin = (0.55 + 0.6) / 2.0;
   const double sigma_fat = (0.04 + 0.05) / 2.0;
   const double sigma_muscle = (0.72 + 0.75) / 2.0;

   // const value for density of phantom
   const double rho_skin = 1109.0;
   const double rho_fat = 911.0;
   const double rho_muscle = 1040.0;
}


#endif