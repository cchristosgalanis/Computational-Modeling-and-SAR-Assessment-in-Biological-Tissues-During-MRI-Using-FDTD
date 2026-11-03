#include"Maxwell2D.hpp"
#include"Config.hpp"
#include<cmath>
#include<iostream>
#include<vector>

int main(){
    // object of solver
    Maxwell2D solver;

    int N_total = Config::Nx_points * Config::Ny_points;

    std::vector<double> sigma_ex(N_total, 0.0);
    std::vector<double> sigma_ey(N_total, 0.0);
    std::vector<double> sigma_mx(N_total, 0.0);
    std::vector<double> sigma_my(N_total, 0.0);
    std::vector<double> eps_r(N_total, 0.0);
    std::vector<double> rho(N_total, 0.0);

    solver.create_grid(Config::Nx_points, Config::Ny_points, sigma_ex.data(), sigma_ey.data(), sigma_mx.data(), sigma_my.data(), eps_r.data(), rho.data());


   return 0;
}