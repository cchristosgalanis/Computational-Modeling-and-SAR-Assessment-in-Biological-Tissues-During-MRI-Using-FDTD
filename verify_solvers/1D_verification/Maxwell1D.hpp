#ifndef MAXWELL1D_HPP
#define MAXWELL1D_HPP

class Maxwell1D {
    public:
        // Function for FDTD approach (CW verification)
        void FDTD_solver(double T_total, int N_total, double x_start, double x_end,
                         double *X, double *E_present, double *E_future,
                         double *H_present, double *H_future, double c,
                         double *C_ea, double *C_eb, double *C_ha, double *C_hb,
                         double freq, double *cond_e, double *SAR, double *rho,
                         double *E_max);

        // Function to compute coefficients for using PML
        void coef_values(int N_total, double *C_ea, double *C_eb, double *C_ha, double *C_hb,
                         double eps_0, double mu_0, double x_start, double x_end, double c,
                         double *cond_e, double *cond_m, double *eps_r);

        // Function to compute sigma_e, sigma_m, eps_r and rho for homogeneous domain
        void conductivity_terms(double *cond_e, double *cond_m, double *eps_r, double *rho);
};

#endif