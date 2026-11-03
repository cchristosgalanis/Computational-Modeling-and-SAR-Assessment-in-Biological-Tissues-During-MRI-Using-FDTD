#include"Config.hpp"
#include"Maxwell2D.hpp"
#include<cmath>

/*
    functions implementations for 2D solver 
*/

// L2 norm function's implementaion
double Maxwell2D::L2n_norm(double x, double y, double x_center, double y_center){
    return std::sqrt(std::pow((x-x_center),2) + std::pow(y-y_center,2)); // d = sqrt((x-x_c)^2 + (y-y_c)^2)
}

// function to create grid
void Maxwell2D::create_grid(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey,
    double *sigma_mx, double *sigma_my, double *eps_r, double *rho){
    // compute dx and dy
    double dx = (Config::x_end - Config::x_start) / (Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Ny_points - 1);

    // compute real center value
    double x_center = (Nx_points * dx) / 2.0;
    double y_center = (Ny_points * dy) / 2.0;   

    // parameters for polynomial approach
    int m = 3;
    double sigma_max = (m + 1) / (150.0 * Config::pi * dx);

    for (int i=0; i<Nx_points; i++){
        for (int j=0; j<Ny_points; j++){
            // idx for flatten memory
            int idx = i * Nx_points + j;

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
            }
            else if (i >= Nx_points - Config::R_pml){
                sigma_ex[idx] = sigma_max * std::pow((double)(i-(Nx_points - Config::R_pml)+1)/Config::R_pml,m);
                sigma_mx[idx] = sigma_mx[idx] * (Config::mu_0 / Config::eps_0);
            }

            // compute PML in Y-axe
            if (j < Config::L_pml){
                sigma_ey[idx] = sigma_max * std::pow((double)(Config::L_pml - i)/Config::L_pml,m);
                sigma_my[idx] = sigma_my[idx] * (Config::mu_0 / Config::eps_0);
            }
            else if (j >= Ny_points - Config::L_pml){
                sigma_ey[idx] = sigma_max * std::pow((double)(i-(Ny_points-Config::L_pml)+1),m);
                sigma_my[idx] = sigma_ey[idx] * (Config::mu_0 / Config::eps_0);
            }

            // check position to create phantom circles | outside PML
            if (!(i<Config::L_pml || i>=Nx_points-Config::R_pml || j<Config::L_pml || j>=Ny_points-Config::L_pml)){
                double d = L2n_norm(x,y,x_center,y_center);

                /*
                    Interface boundaries | Tolerance band is: |d - R| <= dx/2
                */

                // Muscle -> Fat boundary
                if (std::abs(d-Config::R_muscle) <= dx/2.0){
                    sigma_ex[idx] = sigma_ey[idx] = (Config::sigma_muscle+Config::R_muscle)/2.0;
                    sigma_mx[idx] = sigma_my[idx] = 0.0;
                    eps_r[idx] = (Config::eps_r_muscle + Config::eps_r_fat) / 2.0;   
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
                    eps_r[idx] = Config::eps_r_skin/2.0;
                }

                /* 
                    circles for each domain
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
            }
        }
    }
}