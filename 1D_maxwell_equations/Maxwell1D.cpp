#include "Maxwell1D.hpp"
#include<iostream>
#include<cmath> 

/* 
    creating 1D Maxwell equations with Gaussing pulse and zero velocity as initial conditions, and Dirichlet boundary conditions. 
*/

// create function to compute conductivity terms
void Maxwell1D::conductivity_terms(int L_pml, int R_pml, int N_points, double x_start, double x_end, double *cond_e, double *cond_m, double eps_0, double mu_0){
    /*
        function to compute conductivity terms for PML fields 

    */

    // variables in this function
    double m = 3.0; // variable for polynomial approach
    double d = 10.0; // variable for total lenght of PML in each sides
    double pi = std::acos(-1.0);

    int N_total = L_pml + R_pml + N_points;
    double dx = (x_end - x_start) / (N_total - 1);

    double sigma_max = (m+1) / (150 * pi * dx);

    for (int i=0; i<N_total; i++){
        if (i<L_pml) {
            cond_e[i] = sigma_max * std::pow((10-i)/d,m);
        }
        else if (i>N_points+10){
            cond_e[i] = sigma_max * std::pow((i-(N_points+10))/d,m);
        }
        else {
            cond_e[i] = 0.0;
        }
        cond_m[i] = cond_e[i] * (eps_0 / mu_0);
    }
}

// create function for coef arrays
void Maxwell1D::coef_values(int N_total, double *C_ea, double *C_eb, double *C_ha, double *C_hb, double eps_0, double mu_0, double x_start, double x_end, double c, double *sigma_e, double *sigma_m){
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
        C_ea[i] = (2*eps_0 - sigma_e[i]*dt) / (2*eps_0 + sigma_e[i]*dt);
        C_eb[i] = (2*dt) / ((2*eps_0 + sigma_e[i]*dt)*dx);

        // compute coefficients for magnetic field
        C_ha[i] = (2*mu_0 - sigma_m[i]*dt) / (2*mu_0 + sigma_m[i]*dt);
        C_hb[i] = (2*dt) / ((2*mu_0 + sigma_m[i]*dt)*dx);
    }
}

//function to create grid for 1D equation 
void Maxwell1D::create_grid(double T_total,int N_total, double x_start, double x_end, double c ,double *X, double *T){
    // compute steps
    double dx = (x_end - x_start) / (N_total - 1);
}


// function to compute homogeneous solution of 1D wave equation
void Maxwell1D::homogeneous_solution(double T_total,int N_points,double x_start, double x_end, double *X, double *E_present, double *E_future, double *H_present, double *H_future, double c, double eps_0, double mu_0){
    double dx = (x_end - x_start) / (N_points - 1);

    double dt = 0.99 * dx / c; // CFL condition for stability
    int N_steps = std::ceil(T_total / dt);

    // const values for Gaussian pulse
    const double m = (x_end - x_start) / 2;
    const double sigma = 0.05; 

    // compute coefficients for each field
    double coef_E = dt / (eps_0 * dx);
    double coef_H = dt / (mu_0 * dx);

    // initialize E_present for t = 0
    for (int i=0; i < N_points; i++){
        E_present[i] = std::exp(-std::pow(X[i] - m, 2) / (2 * std::pow(sigma, 2)));
        H_present[i] = 0.0; // initial condition for H field
    }

    // Dirichlet boundary conditions for E field
    E_present[0] = 0.0;
    E_present[N_points - 1] = 0.0; 

    
    for (int n=0; n < N_steps; n++){
        for (int i=0; i<N_points-1; i++){
            H_future[i] = H_present[i] - coef_H * (E_present[i+1] - E_present[i]);
        }

        for (int i=1; i<N_points-1; i++){
            E_future[i] = E_present[i] - coef_E * (H_future[i] - H_future[i-1]);
        }

        E_future[0] = 0.0;
        E_future[N_points - 1] = 0.0; 

        for (int i=0; i < N_points - 1; i++){
            E_present[i] = E_future[i];

            H_present[i] = H_future[i];
        }
    }
}

    

