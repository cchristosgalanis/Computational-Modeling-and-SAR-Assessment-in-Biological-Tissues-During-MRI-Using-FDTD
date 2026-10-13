#include "Maxwell1D.hpp"
#include "Config.hpp"
#include<iostream>
#include<cmath>
#include<vector>
#include<fstream>
#include<algorithm>

int main(){
    // creating object 
    Maxwell1D solver;

    // total value of grid points LeftPML + N_points + RightPML
    int N_total = Config::L_pml + Config::N_points + Config::R_pml + 2*Config::empty_space;
    int tissue_start = Config::L_pml + Config::empty_space;
    int tissue_end = Config::L_pml + Config::empty_space + Config::N_points;

    // creating vectors for FDTD
    std::vector<double> E_present(N_total, 0.0);
    std::vector<double> E_future(N_total, 0.0);
    std::vector<double> H_present(N_total, 0.0);
    std::vector<double> H_future(N_total, 0.0);
    std::vector<double> X(N_total, 0.0);
    // vectors for coefficients terms 
    std::vector<double> C_ea(N_total, 0.0);
    std::vector<double> C_eb(N_total, 0.0);
    std::vector<double> C_ha(N_total, 0.0);
    std::vector<double> C_hb(N_total, 0.0);
    // vector for dielectric value 
    std::vector<double> eps_r(N_total, 0.0);
    // vector for SAR 
    std::vector<double> SAR(N_total, 0.0);

    // vectors for conductivity terms
    std::vector<double> cond_e(N_total, 0.0);
    std::vector<double> cond_m(N_total, 0.0);

    // creating conductivity terms for PML boundaries
    solver.conductivity_terms(Config::L_pml, Config::R_pml, Config::N_points, Config::empty_space,Config::x_start, Config::x_end, cond_e.data(), cond_m.data(), eps_r.data(), Config::eps_0, Config::mu_0, Config::sigma_e, Config::eps_r);

    // compute coef terms 
    solver.coef_values(N_total, C_ea.data(), C_eb.data(), C_ha.data(), C_hb.data(), Config::eps_0, Config::mu_0, Config::x_start, Config::x_end, Config::c, cond_e.data(), cond_m.data(), eps_r.data());

    // creating grid for FDTD
    solver.create_grid(N_total, Config::x_start, Config::x_end, Config::c,X.data());

    // call FDTD approach 
    solver.homogeneous_solution(Config::T_total, N_total, Config::x_start, Config::x_end, X.data(), E_present.data(), E_future.data(), H_present.data(), H_future.data(), Config::c, C_ea.data(), C_eb.data(), C_ha.data(), C_hb.data(), Config::freq, Config::BW, cond_e.data(), SAR.data(), Config::rho);
    
    for (int i = 0; i < N_total; i++) {
        if (i < tissue_start || i >= tissue_end) {
            SAR[i] = 0.0;
        }
    }

    for (int i=0; i<N_total; i++){
        if (SAR[i] != 0.0){
            std::cout << "SAR: " << SAR[i] << std::endl;
        }
    }

    // // block of code to produce .csv file
    // double dx = (Config::x_end - Config::x_start) / (Config::N_points - 1);
    // // create output file 
    // std::ofstream out_file("FDTD_Empty_Space_1D.csv");
    // out_file << "x,E,H,SAR\n";

    // for (int i = 0; i < N_total; i++) {
    //     double x_coord = Config::x_start + i * dx;
    //     out_file << x_coord << ","
    //              << E_future[i] << "," 
    //              << H_future[i] << ","
    //              << SAR[i] << "\n";    
    // }
    
    // out_file.close();

    // std::cout << "\nFinal FDTD snapshot successfully exported to 'FDTD_Const_Er_1D.csv'\n";

    return 0;
}
