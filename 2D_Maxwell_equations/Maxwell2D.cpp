#include"Config.hpp"
#include"Maxwell2D.hpp"
#include<cmath>
#include<vector>
#include<omp.h>

/*
    functions implementations for 2D solver 
*/

// L2 norm function's implementaion
double Maxwell2D::L2n_norm(double x, double y, double x_center, double y_center){
    return std::sqrt(std::pow((x-x_center),2) + std::pow(y-y_center,2)); // d = sqrt((x-x_c)^2 + (y-y_c)^2)
}

// function to create coil for source term
void Maxwell2D::source_rungs(int Nx_points, int Ny_points, std::vector<Config::Rung> &coil){
    // compute dx and dy
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);

    // center for domain
    double x_center = Config::x_start + (Nx_points - 1) * dx / 2.0;
    double y_center = Config::y_start + (Ny_points - 1) * dy / 2.0;

    // compute coordinates and phase
    for (int i=0; i<Config::rungs; i++){
        double phi = i * (2*Config::pi / Config::rungs); // compute phase

        // compute coordinates
        double x = x_center + Config::R_coil * std::cos(phi);
        double y = y_center + Config::R_coil * std::sin(phi);

        // tranform real coordinates to grids indexes
        int i_rung = std::round(x/dx);
        int j_rung = std::round(y/dy);

        Config::Rung rung;
        rung.i = i_rung;
        rung.j = j_rung;
        rung.phase = phi;

        coil.push_back(rung);
    }
}

// function to compute current to each rung
double Maxwell2D::I_rung(double I_0, int rungs, int curr_rung){
    return I_0 * std::cos((2*Config::pi * (curr_rung+1)) / rungs); // using curr_rung+1 because in compute source funtion k=0 for initial value
}

void Maxwell2D::compute_source(int Nx_points, int Ny_points, double *Ez_future, double *Ezx_future, double *Ezy_future, int n_step, double dt, std::vector<Config::Rung> &coil){
    double t_0 = 3.0 / Config::BW;
    double T_pulse = 2.0 * t_0;
    double t = n_step * dt;

    if (t > T_pulse) return;

    // matric for rung
    const double w[3][3] = {
        {0.0625, 0.125, 0.0625},
        {0.1250, 0.250, 0.1250},
        {0.0625, 0.125, 0.0625}
    };

    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double scaler_factor = dt / (Config::eps_0 * (dx * dy));

    // compute sinc with hannin
    double arg = Config::pi * Config::BW * (t - t_0);
    double raw_sinc = (std::abs(arg) > 1e-10) ? (std::sin(arg) / arg) : 1.0;
    double hanning = 0.5 * (1.0 - std::cos(2.0 * Config::pi * t / T_pulse));
    double envelope = Config::I_0 * raw_sinc * hanning;

    double omega_t = 2.0 * Config::pi * Config::freq * (t - t_0);

    for (size_t k = 0; k < coil.size(); k++){
        int ic = coil[k].i;
        int jc = coil[k].j;
        double phase = coil[k].phase;

        // Quadrature drive 
        double I_source = envelope * std::sin(omega_t - phase);
        double delta_E = scaler_factor * I_source;

        // initial pulse distribution
        for (int di = -1; di <= 1; di++){
            int ni = ic + di;
            if (ni <= 0 || ni >= Nx_points - 1) continue;

            for (int dj = -1; dj <= 1; dj++){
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



// function to create grid
void Maxwell2D::create_grid(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey,
    double *sigma_mx, double *sigma_my, double *eps_r, double *rho){
    // compute dx and dy
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);

    // compute real center value
    double x_center = Config::x_start + (Nx_points - 1) * dx / 2.0;
    double y_center = Config::y_start + (Ny_points - 1) * dy / 2.0;

    // parameters for polynomial approach
    int m = 3;
    double sigma_max = (m + 1) / (150.0 * Config::pi * dx);

    for (int i=0; i<Nx_points; i++){
        for (int j=0; j<Ny_points; j++){
            // idx for flatten memory
            int idx = i * Ny_points + j;

            // compute real x and y values
            double x = i * dx;
            double y = j * dy;

            /*
                assume that all space is a rectangle and phantom circles are in there
            */

            // compute PML in X-axe
            if (i < Config::L_pml){
                sigma_ex[idx] = sigma_max * std::pow((double)(Config::L_pml - i)/Config::L_pml,m);
                sigma_mx[idx] = sigma_ex[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }
            else if (i >= Nx_points - Config::R_pml){
                sigma_ex[idx] = sigma_max * std::pow((double)(i-(Nx_points - Config::R_pml)+1)/Config::R_pml,m);
                sigma_mx[idx] = sigma_ex[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }

            // compute PML in Y-axe
            if (j < Config::L_pml){
                sigma_ey[idx] = sigma_max * std::pow((double)(Config::L_pml - j)/Config::L_pml,m);
                sigma_my[idx] = sigma_ey[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }
            else if (j >= Ny_points - Config::L_pml){
                sigma_ey[idx] = sigma_max * std::pow((double)(j-(Ny_points-Config::L_pml)+1)/Config::L_pml,m);
                sigma_my[idx] = sigma_ey[idx] * (Config::mu_0 / Config::eps_0);
                eps_r[idx] = 1.0;
            }

            // check position to create phantom circles | outside PML
            if (!(i<Config::L_pml || i>=Nx_points-Config::R_pml || j<Config::L_pml || j>=Ny_points-Config::L_pml)){
                double d = L2n_norm(x,y,x_center,y_center);

                /* 
                    circles for each
                */

                // muscle circle
                if (d <= Config::R_muscle){
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_muscle;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = Config::eps_r_muscle;
                    rho[idx] = Config::rho_muscle;
                }
                // fat circle
                else if (d <= Config::R_fat){
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_fat;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = Config::eps_r_fat;
                    rho[idx] = Config::rho_fat;
                }
                // skin circle
                else if (d <= Config::R_skin){
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_skin;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = Config::eps_r_skin;
                    rho[idx] = Config::rho_skin;
                }
                // air cirlce
                else {
                    sigma_ex[idx] = sigma_ey[idx] = 0.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = 1.0;
                    rho[idx] = 0.0;
                }


                /*
                    Interface boundaries | Tolerance band is: |d - R| <= dx/2
                */

                // Muscle -> Fat boundary
                if (std::abs(d-Config::R_muscle) <= dx/2.0){
                    sigma_ex[idx] = sigma_ey[idx] = (Config::sigma_muscle + Config::sigma_fat)/2.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = (Config::eps_r_muscle + Config::eps_r_fat) / 2.0;  // normalize dielectric value  
                }
                // Fat -> Skin boundary
                if (std::abs(d-Config::R_fat) <= dx/2.0){
                    sigma_ex[idx] = sigma_ey[idx] = (Config::sigma_fat + Config::sigma_skin)/2.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = (Config::eps_r_fat + Config::eps_r_skin)/2.0;
                }
                // Skin -> air boundary
                if (std::abs(d-Config::R_skin) <= dx/2.0){
                    sigma_ex[idx] = sigma_ey[idx] = Config::sigma_skin/2.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = (Config::eps_r_skin + 1.0)/2.0;
                }
            }
        }
    }
}


// function to compute coef values for Electric field from Berenger approach (Ez = Ezx + Ezy)
void Maxwell2D::coef_val_electric(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey, double *eps_r, double *C_ezx1, double *C_ezx2,
    double *C_ezy1, double *C_ezy2){

        // compute dx, dy and dt by CFL approach
        double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
        double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
        double dt = 0.95 / (Config::c * std::sqrt(std::pow(1.0/dx,2) + std::pow(1.0/dy,2)));
    
        for (int i=0; i<Nx_points; i++){
            for (int j=0; j<Ny_points; j++){
                int idx = i * Ny_points + j;

                // coef values for Ezx field
                C_ezx1[idx] = (2.0*Config::eps_0*eps_r[idx] - sigma_ex[idx]*dt) / (2.0*Config::eps_0*eps_r[idx] + sigma_ex[idx]*dt);
                C_ezx2[idx] = (2.0*dt) / ((2.0*Config::eps_0*eps_r[idx]+sigma_ex[idx]*dt)*dx);

                // coef values for Ezy field
                C_ezy1[idx] = (2.0*Config::eps_0*eps_r[idx] - sigma_ey[idx]*dt) / (2.0*Config::eps_0*eps_r[idx] + sigma_ey[idx]*dt);
                C_ezy2[idx] = (2.0*dt) / ((2.0*Config::eps_0*eps_r[idx] + sigma_ey[idx]*dt)*dy);
            }
        }
}


// function to compute coef values for magnetic field (Hx | Hy)
void Maxwell2D::coef_val_magnetic(int Nx_points, int Ny_points, double *sigma_mx, double *sigma_my, double *C_hx1, double *C_hx2,
    double *C_hy1, double *C_hy2){
        // compute dx, dy and dt
        double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
        double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
        double dt = 0.95 / (Config::c * std::sqrt(std::pow(1.0/dx,2) + std::pow(1.0/dy,2)));

        for (int i=0; i<Nx_points; i++){
            for (int j=0; j<Ny_points; j++){
                int idx = i * Ny_points + j;

                // coef variables for X-axe
                C_hx1[idx] = (2.0*Config::mu_0 - sigma_my[idx]*dt) / (2.0*Config::mu_0 + sigma_my[idx]*dt);
                C_hx2[idx] = (2.0 * dt) / ((2.0*Config::mu_0 + sigma_my[idx]*dt)*dy);

                // coef variables for Y-axe
                C_hy1[idx] = (2.0*Config::mu_0 - sigma_mx[idx]*dt) / (2.0*Config::mu_0 + sigma_mx[idx]*dt);
                C_hy2[idx] = (2.0*dt) / ((2.0*Config::mu_0 + sigma_mx[idx]*dt)*dx);
            }
        }
}


// FDTD solver
void Maxwell2D::FDTD_solver(int Nx_points, int Ny_points, const double *C_ezx1, const double *C_ezx2, const double *C_ezy1, const double *C_ezy2,
            const double *C_hx1, const double *C_hx2, const double *C_hy1, const double *C_hy2, std::vector<Config::Rung> &coil, const double *sigma_ex, 
            const double *rho, double* __restrict__ Hx_present, double* __restrict__ Hx_future, double* __restrict__  Hy_present, double* __restrict__ Hy_future, double* __restrict__ Ezx_present, double* __restrict__  Ezx_future, double* __restrict__ Ezy_present,
            double* __restrict__  Ezy_future, double* __restrict__ Ez_present, double* __restrict__ Ez_future, double *SAR, double* Ez_t1, double* Hx_t1, double* Hy_t1, double* Ez_t2, double* Hx_t2, double* Hy_t2, 
            double* Ez_t3, double* Hx_t3, double* Hy_t3){
    
    // compute dx and dy and dt
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);
    double dt = 0.95 / (Config::c * std::sqrt(std::pow(1.0/dx,2) + std::pow(1.0/dy,2)));

    // N_steps for FDTD
    int N_steps = std::ceil(Config::T_total / dt);

    double t_0 = 3.0 / Config::BW;
    double T_larmor = 1.0 / Config::freq;   

    // snapshots
    int n1 = std::round((0.4 * t_0) / dt);                
    int n2 = std::round(t_0 / dt);                         
    int n3 = std::round((t_0 + 0.25 * T_larmor) / dt);             

    // swap pointers
    double* hx_curr_p = Hx_present;
    double* hx_next_p = Hx_future;
    double* hy_curr_p = Hy_present;
    double* hy_next_p = Hy_future;

    double* ezx_curr_p = Ezx_present;
    double* ezx_next_p = Ezx_future;
    double* ezy_curr_p = Ezy_present;
    double* ezy_next_p = Ezy_future;
    double* ez_curr_p  = Ez_present;
    double* ez_next_p  = Ez_future;

    for (int n=0; n<N_steps; n++){
        // compute real time value
        double t = n * dt;

        // magnetic field
        #pragma omp parallel for schedule(guided)
        for (int i=0; i<Nx_points-1; i++){
            for (int j=0; j<Ny_points-1; j++){
                int idx = i * Ny_points + j;

                hx_next_p[idx] = C_hx1[idx] * hx_curr_p[idx] - C_hx2[idx] * (ez_curr_p[idx+1] - ez_curr_p[idx]);
                hy_next_p[idx] = C_hy1[idx] * hy_curr_p[idx] + C_hy2[idx] * (ez_curr_p[idx + Ny_points] - ez_curr_p[idx]);
            }
        }

        // electric field
        #pragma omp parallel for schedule(guided)
        for (int i=1; i<Nx_points-1; i++){
            for (int j=1; j<Ny_points-1; j++){
                int idx = i * Ny_points + j;

                ezx_next_p[idx] = C_ezx1[idx] * ezx_curr_p[idx] + C_ezx2[idx] * (hy_next_p[idx] - hy_next_p[idx-Ny_points]);
                ezy_next_p[idx] = C_ezy1[idx] * ezy_curr_p[idx] - C_ezy2[idx] * (hx_next_p[idx] - hx_next_p[idx-1]);

                ez_next_p[idx] = ezx_next_p[idx] + ezy_next_p[idx];
            }
        }

        // compute source 
        compute_source(Nx_points, Ny_points, ez_next_p, ezx_next_p, ezy_next_p, n, dt, coil);

        // compute SAR
        #pragma omp parallel for schedule(guided)
        for (int i=0; i<Nx_points; i++){
            for (int j=0; j<Ny_points; j++){
                int idx = i * Ny_points + j;
                SAR[idx] += ez_next_p[idx] * ez_next_p[idx] * dt;
            }
        }


        // block to get snapshots
        if (n == n1) {
            #pragma omp parallel for schedule(static)
            for (int i=0; i<Nx_points * Ny_points; i++){
                Ez_t1[i] = ez_next_p[i]; Hx_t1[i] = hx_next_p[i]; Hy_t1[i] = hy_next_p[i];
            }
        } else if (n == n2) {
            #pragma omp parallel for schedule(static)
            for (int i=0; i<Nx_points * Ny_points; i++){
                Ez_t2[i] = ez_next_p[i]; Hx_t2[i] = hx_next_p[i]; Hy_t2[i] = hy_next_p[i];
            }
        } else if (n == n3) {
            #pragma omp parallel for schedule(static)
            for (int i=0; i<Nx_points * Ny_points; i++){
                Ez_t3[i] = ez_next_p[i]; Hx_t3[i] = hx_next_p[i]; Hy_t3[i] = hy_next_p[i];
            }
        }

        // swap values
        std::swap(hx_curr_p, hx_next_p);
        std::swap(hy_curr_p, hy_next_p);
        std::swap(ezx_curr_p, ezx_next_p);
        std::swap(ezy_curr_p, ezy_next_p);
        std::swap(ez_curr_p,  ez_next_p);
    }

    if (N_steps % 2 != 0) {
        #pragma omp parallel for schedule(guided)
        for (int i = 0; i < Nx_points * Ny_points; ++i) {
            Ez_present[i] = Ez_future[i];
            Hx_present[i] = Hx_future[i];
            Hy_present[i] = Hy_future[i];
        }
    }

    // compute average SAR
    #pragma omp parallel for schedule(guided)
    for (int i=0; i<Nx_points; i++){
        for (int j=0; j<Ny_points; j++){
            int idx = i * Ny_points + j;

            if (rho[idx] > 0.0)
                SAR[idx] = (sigma_ex[idx] / (rho[idx] * Config::T_total)) * SAR[idx];
            else 
                SAR[idx] = 0.0;
        }
    }
}
