#ifndef MAXWELL1D_HPP
#define MAXWELL1D_HPP

#include "Config.hpp"

class Maxwell1D{
    public:
        // function to compute analytical solution of 1D wave equation
        void create_grid(double T_total,int N_total, double x_start, double x_end, double c ,double *X, double *T);

        // function for FDTD approach
        void homogeneous_solution(double T_total,int N_points,double x_start, double x_end, double *X, double *E_present, double *E_future, double *H_present, double *H_future, double c, double eps_0, double mu_0);

        // function to compute coefficients for using PML
        void coef_values(int N_total, double *C_ea, double *C_eb, double *C_ha, double *Chb, double eps_0, double mu_0, double x_start, double x_end, double c, double *sigma_e, double *sigma_m);

        // function to compute σ_ε and σ_m
        void conductivity_terms(int L_pml, int R_pml, int N_points, double x_start, double x_end, double *cond_e, double *cond_m, double eps_0, double mu_0);
};

#endif 