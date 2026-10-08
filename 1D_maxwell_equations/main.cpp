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
    int N_total = Config::L_pml + Config::N_points + Config::R_pml;

    // // creating vectors for FDTD
    // std::vector<double> E_present(Config::N_points, 0.0);
    // std::vector<double> E_future(Config::N_points, 0.0);
    // std::vector<double> H_present(Config::N_points, 0.0);
    // std::vector<double> H_future(Config::N_points, 0.0);
    // std::vector<double> Time(5, 0.0);
    // std::vector<double> X(Config::N_points, 0.0);


    std::vector<double> cond_e(N_total, 0.0);
    std::vector<double> cond_m(N_total, 0.0);

    solver.conductivity_terms(Config::L_pml, Config::R_pml, Config::N_points,Config::x_start, Config::x_end, cond_e.data(), cond_m.data(), Config::eps_0, Config::mu_0);

    for (int i=0; i<N_total; i++){
        std::cout << i << ":" << cond_e[i] << " | " << cond_m[i] << std::endl;
    }

    // // creating grid for FDTD
    // solver.create_grid(Config::T_total, Config::N_points, Config::x_start, Config::x_end, Config::c ,X.data(), Time.data());

    // // call FDTD approach 
    // solver.homogeneous_solution(Config::T_total, Config::N_points, Config::x_start, Config::x_end, X.data(), E_present.data(), E_future.data(), H_present.data(), H_future.data(), Config::c, Config::eps_0, Config::mu_0);

    // for (int i=0; i<Config::N_points; i++){
    //     std::cout << "E = " << E_future[i] << " | " << "H = " << H_future[i] << std::endl; 
    // }

    // double dx = (Config::x_end - Config::x_start) / (Config::N_points - 1);
    // // create output file 
    // std::ofstream out_file("FDTD_1DMaxwell.csv");
    // out_file << "x,E,H\n";

    // for (int i = 0; i < Config::N_points; i++) {
    //     double x_coord = Config::x_start + i * dx;
    //     out_file << x_coord << ","
    //              << E_future[i] << "," 
    //              << H_future[i] << "\n";    
    // }
    
    // out_file.close();

    // std::cout << "\n[Success] Final FDTD snapshot successfully exported to 'FDTD_1DMaxwell.csv'\n";
}
