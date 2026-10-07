#include "Maxwell1D.hpp"
#include<iostream>
#include<cmath> 

/* 
    creating 1D Maxwell equations with Gaussing pulse and zero velocity as initial conditions, and Dirichlet boundary conditions. 
*/

//function to create grid for 1D equation 
void Maxwell1D::create_grid(double T_total,int N_points, double x_start, double x_end, double *X, double *T, double c){
    // compute steps
    double dx = (x_end - x_start) / (N_points - 1);

    for (int i=0; i<N_points; i++){
        X[i] = x_start + i*dx;
    }

    double dt = 0.99 * dx / c;
    int N_steps = std::ceil(T_total / dt);

    for (int n=0; n<N_steps; n++){
        T[n] = n*dt;
    }
}


// function to compute homogeneous solution of 1D wave equation
void Maxwell1D::homogeneous_solution(double T_total,int N_points,double x_start, double x_end, double *X, double *T, double *E_past, double *E_present, double *E_future, double *H_past, double *H_present, double *H_future, double c, double eps_0, double mu_0){
    double dx = (x_end - x_start) / (N_points - 1);

    double dt = 0.99 * dx / c; // CFL condition for stability
    int N_steps = std::ceil(T_total / dt);

    // const values for Gaussian pulse
    const double m = (x_end - x_start) / 2;
    const double sigma = 0.5; 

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
            E_past[i] = E_present[i];
            E_present[i] = E_future[i];

            H_past[i] = H_present[i];
            H_present[i] = H_future[i];
        }
    }
}

    

