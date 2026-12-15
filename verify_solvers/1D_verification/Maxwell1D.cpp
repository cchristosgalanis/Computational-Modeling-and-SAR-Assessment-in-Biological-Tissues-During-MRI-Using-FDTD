#include "Maxwell1D.hpp"
#include "Config.hpp"
#include <iostream>
#include <cmath>
#include <algorithm>

// Compute conductivity, permittivity and density terms for homogeneous phantom + PML
void Maxwell1D::conductivity_terms(double *cond_e, double *cond_m, double *eps_r, double *rho) {
    double pi = std::acos(-1.0);

    int m = 3; // polynomial order for PML
    int N_total = Config::L_pml + Config::empty_space + Config::N_points + Config::empty_space + Config::R_pml;
    double dx = (Config::x_end - Config::x_start) / (N_total - 1);
    double sigma_max = (m + 1) / (150.0 * pi * dx);

    int idx_tissue_start = Config::L_pml + Config::empty_space;
    int idx_tissue_end   = idx_tissue_start + Config::N_points;

    for (int i = 0; i < N_total; i++) {
        // Left PML
        if (i < Config::L_pml) {
            cond_e[i] = sigma_max * std::pow((double)(Config::L_pml - i) / (double)Config::L_pml, m);
            cond_m[i] = cond_e[i] * (Config::mu_0 / Config::eps_0);
            eps_r[i]  = 1.0;
            rho[i]    = 0.0;
        }
        // Left empty space
        else if (i < idx_tissue_start) {
            cond_e[i] = 0.0;
            cond_m[i] = 0.0;
            eps_r[i]  = 1.0;
            rho[i]    = 0.0;
        }
        // Homogeneous biological tissue
        else if (i < idx_tissue_end) {
            cond_e[i] = Config::sigma_tissue;
            cond_m[i] = 0.0;
            eps_r[i]  = Config::eps_r_tissue;
            rho[i]    = Config::rho_tissue;
        }
        // Right empty space
        else if (i < N_total - Config::R_pml) {
            cond_e[i] = 0.0;
            cond_m[i] = 0.0;
            eps_r[i]  = 1.0;
            rho[i]    = 0.0;
        }
        // Right PML
        else {
            cond_e[i] = sigma_max * std::pow((double)(i - (N_total - Config::R_pml) + 1) / (double)Config::R_pml, m);
            cond_m[i] = cond_e[i] * (Config::mu_0 / Config::eps_0);
            eps_r[i]  = 1.0;
            rho[i]    = 0.0;
        }
    }

    // Interface averaging at air <-> tissue boundaries
    eps_r[idx_tissue_start]  = (1.0 + Config::eps_r_tissue) / 2.0;
    cond_e[idx_tissue_start] = (0.0 + Config::sigma_tissue) / 2.0;

    eps_r[idx_tissue_end]    = (Config::eps_r_tissue + 1.0) / 2.0;
    cond_e[idx_tissue_end]   = (Config::sigma_tissue + 0.0) / 2.0;
}

// Compute FDTD update coefficients
void Maxwell1D::coef_values(int N_total, double *C_ea, double *C_eb, double *C_ha, double *C_hb,
                            double eps_0, double mu_0, double x_start, double x_end, double c,
                            double *cond_e, double *cond_m, double *eps_r) {
    double dx = (x_end - x_start) / (N_total - 1);
    double dt = 0.99 * dx / c;

    for (int i = 0; i < N_total; i++) {
        C_ea[i] = (2.0 * eps_0 * eps_r[i] - cond_e[i] * dt) / (2.0 * eps_0 * eps_r[i] + cond_e[i] * dt);
        C_eb[i] = (2.0 * dt) / ((2.0 * eps_0 * eps_r[i] + cond_e[i] * dt) * dx);

        C_ha[i] = (2.0 * mu_0 - cond_m[i] * dt) / (2.0 * mu_0 + cond_m[i] * dt);
        C_hb[i] = (2.0 * dt) / ((2.0 * mu_0 + cond_m[i] * dt) * dx);
    }
}

// 1D FDTD solver with monochromatic sinusoidal (CW) excitation for analytical verification
void Maxwell1D::FDTD_solver(double T_total, int N_total, double x_start, double x_end,
                            double *X, double *E_present, double *E_future,
                            double *H_present, double *H_future, double c,
                            double *C_ea, double *C_eb, double *C_ha, double *C_hb,
                            double freq, double *cond_e, double *SAR, double *rho,
                            double *E_max) {
    double pi = std::acos(-1.0);
    double dx = (x_end - x_start) / (N_total - 1);
    double dt = 0.99 * dx / c;
    int N_steps = std::ceil(T_total / dt);

    double H_0 = 15.92; // magnitude of H source (corresponding to B1 = 20 uT)
    double T_period = 1.0 / freq;
    double T_ramp = 3.0 * T_period;             // smooth turn-on over 3 periods
    double t_meas_start = T_total - 4.0 * T_period; // measure over last 4 steady-state periods
    double T_meas = 0.0;

    for (int i = 0; i < N_total; i++) {
        X[i]         = x_start + i * dx;
        E_present[i] = 0.0;
        E_future[i]  = 0.0;
        H_present[i] = 0.0;
        H_future[i]  = 0.0;
        SAR[i]       = 0.0;
        E_max[i]     = 0.0;
    }

    int src_idx = Config::L_pml + Config::empty_space / 2; // index 24 (center of left empty space)

    for (int n = 0; n < N_steps; n++) {
        double t = n * dt;

        // Update H field
        for (int i = 0; i < N_total - 1; i++) {
            H_future[i] = C_ha[i] * H_present[i] - C_hb[i] * (E_present[i + 1] - E_present[i]);
        }

        // Smoothly ramped monochromatic CW sinusoidal source
        double ramp = (t < T_ramp) ? 0.5 * (1.0 - std::cos(pi * t / T_ramp)) : 1.0;
        double H_source = H_0 * ramp * std::sin(2.0 * pi * freq * t);

        // Soft source in left empty space
        H_future[src_idx] += H_source;

        // Update E field
        for (int i = 1; i < N_total - 1; i++) {
            E_future[i] = C_ea[i] * E_present[i] - C_eb[i] * (H_future[i] - H_future[i - 1]);
        }

        // Dirichlet boundary conditions at outer PML edges
        E_future[0] = 0.0;
        E_future[N_total - 1] = 0.0;

        bool in_steady_state = (t >= t_meas_start);
        if (in_steady_state) {
            T_meas += dt;
        }

        for (int i = 0; i < N_total; i++) {
            E_present[i] = E_future[i];
            H_present[i] = H_future[i];

            if (in_steady_state) {
                double absE = std::abs(E_future[i]);
                if (absE > E_max[i]) {
                    E_max[i] = absE;
                }
                SAR[i] += E_future[i] * E_future[i] * dt;
            }
        }
    }

    // Compute steady-state time-averaged SAR
    for (int i = 0; i < N_total; i++) {
        if (rho[i] > 0.0 && T_meas > 0.0) {
            SAR[i] = (cond_e[i] / (rho[i] * T_meas)) * SAR[i];
        } else {
            SAR[i] = 0.0;
        }
    }
}