#include "Maxwell1D.hpp"
#include<iostream>
#include<cmath> 

/* 
    creating 1D Maxwell equations with Gaussing pulse and zero velocity as initial conditions, and Dirichlet boundary conditions. 
*/

// create function to compute conductivity terms
void Maxwell1D::conductivity_terms(int L_pml, int R_pml, int N_points, int empty_space, double x_start, double x_end, double *cond_e, double *cond_m, double *eps_r_val, double eps_0, double mu_0, double sigma_e, double eps_r){
    /*
        function to compute conductivity terms for PML fields 
        *eps_r -> array with dielectric values through field

    */

    // variables in this function 
    double m = 3.0; // variable for polynomial approach (m=3 or m=4)
    double d = L_pml; // variable for total lenght of PML in each sides
    double pi = std::acos(-1.0);

    int N_total = L_pml + empty_space + N_points + empty_space + R_pml;
    double dx = (x_end - x_start) / (N_total - 1);

    double sigma_max = (m+1) / (150 * pi * dx);

    for (int i=0; i<N_total; i++){
        if (i<L_pml) {
            cond_e[i] = sigma_max * std::pow((L_pml-i)/d,m);
            cond_m[i] = cond_e[i] * (mu_0 / eps_0);
            eps_r_val[i] = 1.0;
        }
        else if (i < L_pml + empty_space){
            cond_e[i] = 0.0;
            cond_m[i] = 0.0;
            eps_r_val[i] = 1.0;
        }
        else if (i < L_pml + empty_space + N_points){
            cond_e[i] = sigma_e;
            cond_m[i] = 0.0;
            eps_r_val[i] = eps_r;
        }
        else if (i< N_total - R_pml){
            cond_e[i] = 0.0;
            cond_m[i] = 0.0;
            eps_r_val[i] = 1.0;
        }
        else {
            cond_e[i] = sigma_max * std::pow((i - (N_total - R_pml) + 1)/d,m);
            cond_m[i] = cond_e[i] * (mu_0 / eps_0);
            eps_r_val[i] = 1.0;
        }
    }
}

// create function for coef arrays
void Maxwell1D::coef_values(int N_total, double *C_ea, double *C_eb, double *C_ha, double *C_hb, double eps_0, double mu_0, double x_start, double x_end, double c, double *cond_e, double *cond_m, double *eps_r_val){
    /* 
        Function to create coefficients for PML absorb approach
        N_total -> total size of grid points (PML + N_Points + PML)
        C_ea, C_eb, C_ha, C_hb -> vectors for each coefficient parameter
        eps_0 -> ε_0
        mu_0 -> μ_0
        x_start, x_end -> total lenght (1D approach)
        c -> speed of light (3e8)
    */

    // comute dx value
    double dx = (x_end - x_start) / (N_total - 1);
    // compute dt value with CFL
    double dt = 0.99 * dx / c;

    for (int i=0; i<N_total; i++){
        // compute coefficients for Electric field
        C_ea[i] = (2*eps_0 * eps_r_val[i] - cond_e[i]*dt) / (2*eps_0 * eps_r_val[i] + cond_e[i]*dt);
        C_eb[i] = (2*dt) / ((2*eps_0 * eps_r_val[i] + cond_e[i]*dt)*dx);

        // compute coefficients for magnetic field
        C_ha[i] = (2*mu_0 - cond_m[i]*dt) / (2*mu_0 + cond_m[i]*dt);
        C_hb[i] = (2*dt) / ((2*mu_0 + cond_m[i]*dt)*dx);
    }
}

//function to create grid for 1D equation 
void Maxwell1D::create_grid(int N_total, double x_start, double x_end, double c ,double *X){
    // compute steps
    double dx = (x_end - x_start) / (N_total - 1);

    for (int i=0; i<N_total; i++){
        X[i] = i * dx;
    }
}


// function to compute homogeneous solution of 1D wave equation
void Maxwell1D::homogeneous_solution(double T_total,int N_total,double x_start, double x_end, double *X, double *E_present, double *E_future, double *H_present, double *H_future, double c, double *C_ea, double *C_eb, double *C_ha, double *C_hb, double freq, double BW, double *cond_e, double *SAR, double rho){
    /* 
        main function to compute each field with Yee cell approach and FDTD method. 

        T_total -> total time of simulation
        N_total -> total cell points
        x_start, x_end -> L
        X -> vector with 1D grid
        E_present, E_future -> vectors for electrif field values
        H_present, H_future -> vectors for magnetic field values
        c -> speed of light
        C_ea, C_eb -> coef for electric field
        C_ha, C_hb -> coef for magnetic field 
        freq -> Larmor frequency 
        BW -> Bandwidth 

        As initial source, we imply real source for MRI which is a sinc function multiplied by sine with Larmor frequency. This source is 
        in the center of the grid (center of the total length in 1D approach)
    */

    double pi = std::acos(-1.0);
    
    double dx = (x_end - x_start) / (N_total - 1);

    // initial time for RF pulse 
    double t_0 = 3 / BW;

    // parameters for RF source pulse
    double H_0 = 15.92; // magnitude of pulse
    double H_source = 0.0; 

    double dt = 0.99 * dx / c; // CFL condition for stability
    int N_steps = std::ceil(T_total / dt);

    // const values for Gaussian pulse
    const double m = (x_end - x_start) / 2;
    const double sigma = 0.05; 

    // initialize E_present for t = 0
    for (int i=0; i < N_total; i++){
        E_present[i] = 0.0; // initial state of electric field 
        H_present[i] = 0.0; // initial condition for H field
        // initialize SAR vector
        SAR[i] = 0.0;
    }

    // Dirichlet boundary conditions for E field
    E_present[0] = 0.0;
    E_present[N_total - 1] = 0.0; 

    
    for (int n=0; n < N_steps; n++){
        // compute physical time 
        double t = n * dt;

        for (int i=0; i<N_total-1; i++){
            H_future[i] = C_ha[i] * H_present[i] - C_hb[i] * (E_present[i+1] - E_present[i]);
        }

        if (std::abs(t - t_0) < 1e-10){
            H_source = H_0 * 1.0 * std::sin(2 * pi * freq * t);
        }
        else {
            H_source = H_0 * (std::sin(pi * BW * (t - t_0)) / (pi * BW * (t - t_0))) * std::sin(2*pi * freq * t);
        }

        // set source in the left empty space
        H_future[24] += H_source;

        for (int i=1; i<N_total-1; i++){
            E_future[i] = C_ea[i] * E_present[i] - C_eb[i] * (H_future[i] - H_future[i-1]);
        }

        E_future[0] = 0.0;
        E_future[N_total - 1] = 0.0; 

        for (int i=0; i < N_total; i++){
            E_present[i] = E_future[i];
            H_present[i] = H_future[i];

            SAR[i] += E_future[i] * E_future[i] * dt;
        }
    }

    // compute average SAR
    for (int i=0; i<N_total; i++){
        SAR[i] = (cond_e[i] / (rho * T_total)) * SAR[i];
    }
}

    

