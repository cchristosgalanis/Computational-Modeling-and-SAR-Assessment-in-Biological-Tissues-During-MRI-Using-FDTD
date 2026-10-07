#include"Maxwell1D.hpp"
#include"Config.hpp"
#include<iostream>
#include<cmath>
#include<vector>
#include<fstream>
#include<algorithm>

int main(){
    int N_points = Config::N_points;
    double freq = Config::freq;
    int source_node = N_points / 2; // source node in the middle of the grid

    // CLF condition
    double dt = (Config::x_end - Config::x_start) / Config::c;
    double dx = (Config::x_end - Config::x_start)/(N_points-1);

    // coefficients for the update equations
    double coeff_H = dt / (Config::mu_0 * dx);
    double coeff_E = dt / (Config::eps_0 * dx);

    // initialize electric and magnetic fields
    std::vector<double> E_y(N_points, 0.0);
    std::vector<double> H_z(N_points-1, 0.0);

    for (int n=1; n < Config::time_steps; n++){
        // update magnetic field
        for (int i=0; i < N_points-1; i++){
            H_z[i] += coeff_H * (E_y[i+1] - E_y[i]);
        }

        // update electric field
        for (int i=1; i < N_points; i++){
            E_y[i] += E_y[i] * coeff_E * (H_z[i] - H_z[i-1]);
        }

        // source term: sinusoidal source at the source node
        E_y[source_node] += std::sin(2.0 * Config::pi * freq * n * dt);

        // Dirichlet Conditions
        E_y[0] = 0.0;
        E_y[N_points - 1] = 0.0;
    }

    // create output file 
    std::ofstream out_file("FDTD_wave_equation_results_100FourierTerms.csv");
    out_file << "x,E\n";

    for (int i = 0; i < N_points; i++) {
        double x_coord = Config::x_start + i * dx;
        out_file << x_coord << ","
                 << E_y[i] << "\n";    
    }
    
    out_file.close();

    std::cout << "\n[Success] Final FDTD snapshot successfully exported to 'FDTD_wave_equation_results_100FourierTerms.csv'\n";
}