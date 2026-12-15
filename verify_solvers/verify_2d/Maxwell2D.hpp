#ifndef MAXWELL2D_HPP
#define MAXWELL2D_HPP

#include <vector>
#include "Config.hpp"

class Maxwell2D {
    public:
        // Create 2D grid with Berenger PML and homogeneous cylindrical phantom
        void create_grid(int Nx_points, int Ny_points,
                         double *sigma_ex, double *sigma_ey,
                         double *sigma_mx, double *sigma_my,
                         double *eps_r, double *rho);

        // Compute FDTD update coefficients
        void coef_val_electric(int Nx_points, int Ny_points,
                               double *sigma_ex, double *sigma_ey, double *eps_r,
                               double *C_ezx1, double *C_ezx2,
                               double *C_ezy1, double *C_ezy2);

        void coef_val_magnetic(int Nx_points, int Ny_points,
                               double *sigma_mx, double *sigma_my,
                               double *C_hx1, double *C_hx2,
                               double *C_hy1, double *C_hy2);

        // Create idealized 32-rung Birdcage coil positions and phases
        void source_rungs(int Nx_points, int Ny_points, std::vector<Config::Rung> &coil);

        // 2D TMz FDTD solver with CW excitation for steady-state verification
        void FDTD_solver(int Nx_points, int Ny_points,
                         const double *C_ezx1, const double *C_ezx2,
                         const double *C_ezy1, const double *C_ezy2,
                         const double *C_hx1, const double *C_hx2,
                         const double *C_hy1, const double *C_hy2,
                         std::vector<Config::Rung> &coil,
                         const double *sigma_ex, const double *rho,
                         double* __restrict__ Hx_present, double* __restrict__ Hx_future,
                         double* __restrict__ Hy_present, double* __restrict__ Hy_future,
                         double* __restrict__ Ezx_present, double* __restrict__ Ezx_future,
                         double* __restrict__ Ezy_present, double* __restrict__ Ezy_future,
                         double* __restrict__ Ez_present, double* __restrict__ Ez_future,
                         double *Ez_max, double *SAR);

    private:
        double L2n_norm(double x, double y, double x_center, double y_center);

        void compute_source(int Nx_points, int Ny_points,
                            double *Ez_future, double *Ezx_future, double *Ezy_future,
                            int n_step, double dt, std::vector<Config::Rung> &coil);
};

#endif