#ifndef CONFIG_HPP
#define CONFIG_HPP

# include <cmath>

namespace Config{
    const int N_points = 1500;
    const int Nx_points = 700;
    const int Ny_points = 700;
    const double T_total = 400e-9; // time of simulation 
    const double x_start = 0.0;
    const double x_end = 0.8;
    const double y_start = 0.0;
    const double y_end = 0.8;
    
    // const variables for problem
    const double c = 2.998e8;
    const double pi = std::acos(-1.0);
    const double mu_0 = 4.0 * pi * 1e-7;
    const double eps_0 = 8.854e-12;

    // Z_0 value
    const double Z_0 = std::sqrt(mu_0 / eps_0);

    /*
        constant parameters for 1D MRI simulation for constant dielectric 1.5 Τ
    */

    // parameters for creating each RF pulse 
    const double freq = 63.87e6; // frequency
    const double BW = 20.0e6; // bandwidth

    // const values for PML 
    const int L_pml = 16;
    const int R_pml = 16;
    const int empty_space = 16; 

    // const values for each radius | R_muscle < R_fat < R_skin
    const double R_muscle = 0.15;
    const double R_fat = 0.19; // assume that typical fat is 3cm
    const double R_skin = 0.195; // assume that typical skin is 1cm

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


   // struct for rungs Source 
   struct Rung{
        int i; // x-idx 
        int j; // y-idx
        double phase; // phase
   };

   // paremeters for Birdcage coil
   const int rungs = 32;
   const double R_coil = 0.32;
   const double H_target = 15.92;
   const double E_init = H_target * Z_0; // initial value for electric field for source term
   const double I_0 = 2.0; // current value for source -> Htarget = 15.92 A/m
}
#endif