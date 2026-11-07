#include"Maxwell2D.hpp"
#include"Config.hpp"
#include<cmath>
#include<iostream>
#include<vector>
#include<fstream>
#include<algorithm>
#include<omp.h>

int main(){
    // using all CPU cores
    omp_set_num_threads(8);

    int N_total = Config::Nx_points * Config::Ny_points;

    // vectors for grid 
    std::vector<double> sigma_ex(N_total, 0.0);
    std::vector<double> sigma_ey(N_total, 0.0);
    std::vector<double> sigma_mx(N_total, 0.0);
    std::vector<double> sigma_my(N_total, 0.0);
    std::vector<double> eps_r(N_total, 1.0);
    std::vector<double> rho(N_total, 0.0);

    /*
    vectors for coef values
    */
    // electric field
    std::vector<double> C_ezx1(N_total, 0.0);
    std::vector<double> C_ezx2(N_total, 0.0);
    std::vector<double> C_ezy1(N_total, 0.0);
    std::vector<double> C_ezy2(N_total, 0.0);
    // magnetic field
    std::vector<double> C_hx1(N_total, 0.0);
    std::vector<double> C_hx2(N_total, 0.0);
    std::vector<double> C_hy1(N_total, 0.0);
    std::vector<double> C_hy2(N_total, 0.0);

    // vectors for electric and magnetic field
    std::vector<double> Ezx_present(N_total, 0.0);
    std::vector<double> Ezx_future(N_total, 0.0);
    std::vector<double> Ezy_present(N_total, 0.0);
    std::vector<double> Ezy_future(N_total, 0.0);
    std::vector<double> Ez_present(N_total, 0.0);
    std::vector<double> Ez_future(N_total, 0.0);
    std::vector<double> Hx_present(N_total, 0.0);
    std::vector<double> Hx_future(N_total, 0.0);
    std::vector<double> Hy_present(N_total, 0.0);
    std::vector<double> Hy_future(N_total, 0.0);

    // snapshot vectors
    std::vector<double> Ez_t1(N_total, 0.0), Hx_t1(N_total, 0.0), Hy_t1(N_total, 0.0);
    std::vector<double> Ez_t2(N_total, 0.0), Hx_t2(N_total, 0.0), Hy_t2(N_total, 0.0);
    std::vector<double> Ez_t3(N_total, 0.0), Hx_t3(N_total, 0.0), Hy_t3(N_total, 0.0);

    // vector for SAR 
    std::vector<double> SAR(N_total, 0.0);


    /* 
    
        solver
        
        
    */

    // object of solver
    Maxwell2D solver;

    std::vector<Config::Rung> rung;

    std::cout << "Simulation started...\n";

    // creating grid
    solver.create_grid(Config::Nx_points, Config::Ny_points, sigma_ex.data(), sigma_ey.data(), sigma_mx.data(), sigma_my.data(), eps_r.data(), rho.data());

    // compute electric field coef values
    solver.coef_val_electric(Config::Nx_points, Config::Ny_points, sigma_ex.data(), sigma_ey.data(), eps_r.data(), C_ezx1.data(),
    C_ezx2.data(), C_ezy1.data(), C_ezy2.data());

    // compute magnetic field coef values
    solver.coef_val_magnetic(Config::Nx_points, Config::Ny_points, sigma_mx.data(), sigma_my.data(), C_hx1.data(), C_hx2.data(), C_hy1.data(), C_hy2.data());

    // create source rungs
    solver.source_rungs(Config::Nx_points, Config::Ny_points, rung);

    // FDTD solver
    solver.FDTD_solver(Config::Nx_points, Config::Ny_points, C_ezx1.data(), C_ezx2.data(), C_ezy1.data(), C_ezy2.data(), C_hx1.data(), C_hx2.data(),
    C_hy1.data(), C_hy2.data(), rung, sigma_ex.data(), rho.data(), Hx_present.data(), Hx_future.data(), Hy_present.data(), Hy_future.data(), Ezx_present.data(), Ezx_future.data(),
    Ezy_present.data(), Ezy_future.data(), Ez_present.data(), Ez_future.data(), SAR.data(),
    Ez_t1.data(), Hx_t1.data(), Hy_t1.data(),
    Ez_t2.data(), Hx_t2.data(), Hy_t2.data(),
    Ez_t3.data(), Hx_t3.data(), Hy_t3.data());

    /* 

        saving datas to .csv

    */

//     double dx = (Config::x_end - Config::x_start) / (Config::Nx_points - 1);
//     double dy = (Config::y_end - Config::y_start) / (Config::Ny_points - 1);

//     std::ofstream out_file("FDTD_2D.csv");
//     out_file << "x,y,Ez,Hx,Hy,SAR\n";

//     for (int i=0; i<Config::Nx_points; i++){
//         for (int j=0; j<Config::Ny_points; j++){
//             int idx = i * Config::Ny_points + j;
//             double x = Config::x_start + (i*dx);
//             double y = Config::y_start + (j*dy);

//             out_file << x << ","
//                  << y << "," 
//                  << Ez_future[idx] << ","
//                  << Hx_future[idx] << ","
//                  << Hy_future[idx] << ","
//                  << SAR[idx] << "\n";
//         }
//     }

//    return 0;

// snapshots
    double dx = (Config::x_end - Config::x_start) / (Config::Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Config::Ny_points - 1);
    const double E_limit = 1000.0;
    double H_limit = 5.0; 

    auto save_csv = [&](const std::string& filename, const std::vector<double>& Ez, const std::vector<double>& Hx, const std::vector<double>& Hy) {
        std::ofstream out(filename);
        out << "x,y,Ez,Hx,Hy,SAR\n";
        for (int i=0; i<Config::Nx_points; i++){
            for (int j=0; j<Config::Ny_points; j++){
                int idx = i * Config::Ny_points + j;
                double x = Config::x_start + (i*dx);
                double y = Config::y_start + (j*dy);
                double Ez_plot = std::max(-E_limit, std::min(Ez[idx], E_limit));
                double Hx_plot = std::max(-H_limit, std::min(Hx[idx], H_limit));
                double Hy_plot = std::max(-H_limit, std::min(Hy[idx], H_limit));
                out << x << "," << y << "," << Ez_plot << "," << Hx_plot << "," << Hy_plot << "," << SAR[idx] << "\n";
            }
        }
    };

    save_csv("FDTD_2D_t1_Peak.csv", Ez_t1, Hx_t1, Hy_t1);
    save_csv("FDTD_2D_t2_Phantom.csv", Ez_t2, Hx_t2, Hy_t2);
    save_csv("FDTD_2D_t3_Reflection.csv", Ez_t3, Hx_t3, Hy_t3);

    std::cout << "Simulation completed. Saved 3 snapshots.\n";
    return 0;
}