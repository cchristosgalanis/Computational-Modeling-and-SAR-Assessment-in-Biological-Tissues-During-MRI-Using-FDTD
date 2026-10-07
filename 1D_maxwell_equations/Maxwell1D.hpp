#ifndef MAXWELL1D_HPP
#define MAXWELL1D_HPP

#include "Config.hpp"

class Maxwell1D{
    public:
        // function to compute analytical solution of 1D wave equation
        void create_grid(double T_total,int N_points, double x_start, double x_end, double *X, double *T, double c);

        void homogeneous_solution(double T_total,int N_points,double x_start, double x_end, double *X, double *T, double *E_past, double *E_present, double *E_future, double *H_past, double *H_present, double *H_future, double c, double eps_0, double mu_0);
};

#endif 