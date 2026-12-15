#include "Config.hpp"
#include "Maxwell2D.hpp"
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
// #include <omp.h>

// Euclidean distance from domain center
double Maxwell2D::L2n_norm(double x, double y, double x_center, double y_center) {
    return std::sqrt((x - x_center) * (x - x_center) + (y - y_center) * (y - y_center));
}

// Place N=32 idealized Birdcage rungs around a circle of radius R_coil
void Maxwell2D::source_rungs(int Nx_points, int Ny_points, std::vector<Config::Rung> &coil) {
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);

    double x_center = Config::x_start + (Nx_points - 1) * dx / 2.0;
    double y_center = Config::y_start + (Ny_points - 1) * dy / 2.0;

    for (int i = 0; i < Config::rungs; i++) {
        double phi = i * (2.0 * Config::pi / Config::rungs);

        double x = x_center + Config::R_coil * std::cos(phi);
        double y = y_center + Config::R_coil * std::sin(phi);

        Config::Rung rung;
        rung.i = std::round((x - Config::x_start) / dx);
        rung.j = std::round((y - Config::y_start) / dy);
        rung.phase = phi;

        coil.push_back(rung);
    }
}

// Smoothly ramped monochromatic CW quadrature source
void Maxwell2D::compute_source(int Nx_points, int Ny_points,
                               double *Ez_future, double *Ezx_future, double *Ezy_future,
                               int n_step, double dt, std::vector<Config::Rung> &coil) {
    double T_period = 1.0 / Config::freq;
    double T_ramp = 3.0 * T_period; // smooth turn-on over 3 Larmor periods
    double t = n_step * dt;

    const double w[3][3] = {
        {0.0625, 0.125, 0.0625},
        {0.1250, 0.250, 0.1250},
        {0.0625, 0.125, 0.0625}
    };

    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double scaler_factor = dt / (Config::eps_0 * (dx * dy));

    double ramp = (t < T_ramp) ? 0.5 * (1.0 - std::cos(Config::pi * t / T_ramp)) : 1.0;
    double envelope = Config::I_0 * ramp;
    double omega_t = 2.0 * Config::pi * Config::freq * t;

    for (size_t k = 0; k < coil.size(); k++) {
        int ic = coil[k].i;
        int jc = coil[k].j;
        double phase = coil[k].phase;

        double I_source = envelope * std::sin(omega_t - phase);
        double delta_E = scaler_factor * I_source;

        for (int di = -1; di <= 1; di++) {
            int ni = ic + di;
            if (ni <= 0 || ni >= Nx_points - 1) continue;

            for (int dj = -1; dj <= 1; dj++) {
                int nj = jc + dj;
                if (nj <= 0 || nj >= Ny_points - 1) continue;

                int idx = ni * Ny_points + nj;
                double term = 0.5 * delta_E * w[di + 1][dj + 1];

                Ezx_future[idx] += term;
                Ezy_future[idx] += term;
                Ez_future[idx] = Ezx_future[idx] + Ezy_future[idx];
            }
        }
    }
}

// Create Berenger PML and homogeneous cylindrical biological phantom
void Maxwell2D::create_grid(int Nx_points, int Ny_points,
                            double *sigma_ex, double *sigma_ey,
                            double *sigma_mx, double *sigma_my,
                            double *eps_r, double *rho) {
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);

    double x_center = Config::x_start + (Nx_points - 1) * dx / 2.0;
    double y_center = Config::y_start + (Ny_points - 1) * dy / 2.0;

    int m = 3;
    double sigma_max = (m + 1) / (150.0 * Config::pi * dx);

    for (int i = 0; i < Nx_points; i++) {
        for (int j = 0; j < Ny_points; j++) {
            int idx = i * Ny_points + j;
            double x = Config::x_start + i * dx;
            double y = Config::y_start + j * dy;

            // PML along X
            if (i < Config::L_pml) {
                sigma_ex[idx] = sigma_max * std::pow((double)(Config::L_pml - i) / Config::L_pml, m);
                sigma_mx[idx] = sigma_ex[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            } else if (i >= Nx_points - Config::R_pml) {
                sigma_ex[idx] = sigma_max * std::pow((double)(i - (Nx_points - Config::R_pml) + 1) / Config::R_pml, m);
                sigma_mx[idx] = sigma_ex[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }

            // PML along Y
            if (j < Config::L_pml) {
                sigma_ey[idx] = sigma_max * std::pow((double)(Config::L_pml - j) / Config::L_pml, m);
                sigma_my[idx] = sigma_ey[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            } else if (j >= Ny_points - Config::R_pml) {
                sigma_ey[idx] = sigma_max * std::pow((double)(j - (Ny_points - Config::R_pml) + 1) / Config::R_pml, m);
                sigma_my[idx] = sigma_ey[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }

            // Physical domain (outside PML)
            if (!(i < Config::L_pml || i >= Nx_points - Config::R_pml ||
                  j < Config::L_pml || j >= Ny_points - Config::R_pml)) {
                double d = L2n_norm(x, y, x_center, y_center);

                if (d <= Config::R_phantom) {
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_tissue;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = Config::eps_r_tissue;
                    rho[idx] = Config::rho_tissue;
                } else {
                    sigma_ex[idx] = sigma_ey[idx] = 0.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = 1.0;
                    rho[idx] = 0.0;
                }

                // Interface smoothing at tissue <-> air boundary (|d - R| <= dx/2)
                if (std::abs(d - Config::R_phantom) <= dx / 2.0) {
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_tissue / 2.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = (Config::eps_r_tissue + 1.0) / 2.0;
                }
            }
        }
    }
}

// Compute electric field update coefficients (Berenger split-field)
void Maxwell2D::coef_val_electric(int Nx_points, int Ny_points,
                                  double *sigma_ex, double *sigma_ey, double *eps_r,
                                  double *C_ezx1, double *C_ezx2,
                                  double *C_ezy1, double *C_ezy2) {
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double dt = 0.95 / (Config::c * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy)));

    for (int i = 0; i < Nx_points; i++) {
        for (int j = 0; j < Ny_points; j++) {
            int idx = i * Ny_points + j;

            C_ezx1[idx] = (2.0 * Config::eps_0 * eps_r[idx] - sigma_ex[idx] * dt) /
                          (2.0 * Config::eps_0 * eps_r[idx] + sigma_ex[idx] * dt);
            C_ezx2[idx] = (2.0 * dt) / ((2.0 * Config::eps_0 * eps_r[idx] + sigma_ex[idx] * dt) * dx);

            C_ezy1[idx] = (2.0 * Config::eps_0 * eps_r[idx] - sigma_ey[idx] * dt) /
                          (2.0 * Config::eps_0 * eps_r[idx] + sigma_ey[idx] * dt);
            C_ezy2[idx] = (2.0 * dt) / ((2.0 * Config::eps_0 * eps_r[idx] + sigma_ey[idx] * dt) * dy);
        }
    }
}

// Compute magnetic field update coefficients
void Maxwell2D::coef_val_magnetic(int Nx_points, int Ny_points,
                                  double *sigma_mx, double *sigma_my,
                                  double *C_hx1, double *C_hx2,
                                  double *C_hy1, double *C_hy2) {
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double dt = 0.95 / (Config::c * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy)));

    for (int i = 0; i < Nx_points; i++) {
        for (int j = 0; j < Ny_points; j++) {
            int idx = i * Ny_points + j;

            C_hx1[idx] = (2.0 * Config::mu_0 - sigma_my[idx] * dt) /
                         (2.0 * Config::mu_0 + sigma_my[idx] * dt);
            C_hx2[idx] = (2.0 * dt) / ((2.0 * Config::mu_0 + sigma_my[idx] * dt) * dy);

            C_hy1[idx] = (2.0 * Config::mu_0 - sigma_mx[idx] * dt) /
                         (2.0 * Config::mu_0 + sigma_mx[idx] * dt);
            C_hy2[idx] = (2.0 * dt) / ((2.0 * Config::mu_0 + sigma_mx[idx] * dt) * dx);
        }
    }
}

// 2D TMz FDTD solver
void Maxwell2D::FDTD_solver(int Nx_points, int Ny_points,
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
                            double *Ez_max, double *SAR) {
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double dt = 0.95 / (Config::c * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy)));

    int N_steps = std::ceil(Config::T_total / dt);
    double T_period = 1.0 / Config::freq;

    // Measure steady-state amplitude and SAR over the last 2 full Larmor periods
    int n_meas_steps = std::round(2.0 * T_period / dt);
    int n_meas_start = N_steps - n_meas_steps;
    double T_meas = 0.0;

    double* hx_curr_p  = Hx_present;
    double* hx_next_p  = Hx_future;
    double* hy_curr_p  = Hy_present;
    double* hy_next_p  = Hy_future;
    double* ezx_curr_p = Ezx_present;
    double* ezx_next_p = Ezx_future;
    double* ezy_curr_p = Ezy_present;
    double* ezy_next_p = Ezy_future;
    double* ez_curr_p  = Ez_present;
    double* ez_next_p  = Ez_future;

    int progress_step = std::max(1, N_steps / 10);

    for (int n = 0; n < N_steps; n++) {
        // Magnetic field update
        #pragma omp parallel for schedule(guided)
        for (int i = 0; i < Nx_points - 1; i++) {
            for (int j = 0; j < Ny_points - 1; j++) {
                int idx = i * Ny_points + j;
                hx_next_p[idx] = C_hx1[idx] * hx_curr_p[idx] - C_hx2[idx] * (ez_curr_p[idx + 1] - ez_curr_p[idx]);
                hy_next_p[idx] = C_hy1[idx] * hy_curr_p[idx] + C_hy2[idx] * (ez_curr_p[idx + Ny_points] - ez_curr_p[idx]);
            }
        }

        // Electric field update
        #pragma omp parallel for schedule(guided)
        for (int i = 1; i < Nx_points - 1; i++) {
            for (int j = 1; j < Ny_points - 1; j++) {
                int idx = i * Ny_points + j;
                ezx_next_p[idx] = C_ezx1[idx] * ezx_curr_p[idx] + C_ezx2[idx] * (hy_next_p[idx] - hy_next_p[idx - Ny_points]);
                ezy_next_p[idx] = C_ezy1[idx] * ezy_curr_p[idx] - C_ezy2[idx] * (hx_next_p[idx] - hx_next_p[idx - 1]);
                ez_next_p[idx]  = ezx_next_p[idx] + ezy_next_p[idx];
            }
        }

        // Inject CW quadrature Birdcage source
        compute_source(Nx_points, Ny_points, ez_next_p, ezx_next_p, ezy_next_p, n, dt, coil);

        // Record steady-state envelope |Ez| and SAR
        if (n >= n_meas_start) {
            T_meas += dt;

            #pragma omp parallel for schedule(static)
            for (int i = 0; i < Nx_points; i++) {
                for (int j = 0; j < Ny_points; j++) {
                    int idx = i * Ny_points + j;
                    double ez_val = ez_next_p[idx];
                    double abs_ez = std::abs(ez_val);
                    if (abs_ez > Ez_max[idx]) {
                        Ez_max[idx] = abs_ez;
                    }
                    SAR[idx] += ez_val * ez_val * dt;
                }
            }
        }

        std::swap(hx_curr_p, hx_next_p);
        std::swap(hy_curr_p, hy_next_p);
        std::swap(ezx_curr_p, ezx_next_p);
        std::swap(ezy_curr_p, ezy_next_p);
        std::swap(ez_curr_p, ez_next_p);

        if ((n + 1) % progress_step == 0) {
            int pct = static_cast<int>(100.0 * (n + 1) / N_steps);
            std::cout << "Progress: " << pct << "% (" << (n + 1) << "/" << N_steps << " steps)\n";
        }
    }

    // Compute steady-state time-averaged SAR
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < Nx_points; i++) {
        for (int j = 0; j < Ny_points; j++) {
            int idx = i * Ny_points + j;
            if (rho[idx] > 0.0 && T_meas > 0.0) {
                SAR[idx] = (sigma_ex[idx] / (rho[idx] * T_meas)) * SAR[idx];
            } else {
                SAR[idx] = 0.0;
            }
        }
    }
}