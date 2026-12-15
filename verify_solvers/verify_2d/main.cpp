#include "Maxwell2D.hpp"
#include "Config.hpp"
#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <cmath>
// #include <omp.h>

int main() {
    // omp_set_num_threads(8);

    int N_total = Config::Nx_points * Config::Ny_points;

    // Grid material arrays
    std::vector<double> sigma_ex(N_total, 0.0);
    std::vector<double> sigma_ey(N_total, 0.0);
    std::vector<double> sigma_mx(N_total, 0.0);
    std::vector<double> sigma_my(N_total, 0.0);
    std::vector<double> eps_r(N_total, 1.0);
    std::vector<double> rho(N_total, 0.0);

    // Update coefficient arrays
    std::vector<double> C_ezx1(N_total, 0.0), C_ezx2(N_total, 0.0);
    std::vector<double> C_ezy1(N_total, 0.0), C_ezy2(N_total, 0.0);
    std::vector<double> C_hx1(N_total, 0.0),  C_hx2(N_total, 0.0);
    std::vector<double> C_hy1(N_total, 0.0),  C_hy2(N_total, 0.0);

    // Field arrays
    std::vector<double> Ezx_present(N_total, 0.0), Ezx_future(N_total, 0.0);
    std::vector<double> Ezy_present(N_total, 0.0), Ezy_future(N_total, 0.0);
    std::vector<double> Ez_present(N_total, 0.0),  Ez_future(N_total, 0.0);
    std::vector<double> Hx_present(N_total, 0.0),  Hx_future(N_total, 0.0);
    std::vector<double> Hy_present(N_total, 0.0),  Hy_future(N_total, 0.0);

    // Steady-state measurement arrays
    std::vector<double> Ez_max(N_total, 0.0);
    std::vector<double> SAR(N_total, 0.0);

    Maxwell2D solver;
    std::vector<Config::Rung> rung;

    std::cout << "2D homogeneous verification simulation started...\n";

    solver.create_grid(Config::Nx_points, Config::Ny_points,
                       sigma_ex.data(), sigma_ey.data(),
                       sigma_mx.data(), sigma_my.data(),
                       eps_r.data(), rho.data());

    solver.coef_val_electric(Config::Nx_points, Config::Ny_points,
                             sigma_ex.data(), sigma_ey.data(), eps_r.data(),
                             C_ezx1.data(), C_ezx2.data(),
                             C_ezy1.data(), C_ezy2.data());

    solver.coef_val_magnetic(Config::Nx_points, Config::Ny_points,
                             sigma_mx.data(), sigma_my.data(),
                             C_hx1.data(), C_hx2.data(),
                             C_hy1.data(), C_hy2.data());

    solver.source_rungs(Config::Nx_points, Config::Ny_points, rung);

    solver.FDTD_solver(Config::Nx_points, Config::Ny_points,
                       C_ezx1.data(), C_ezx2.data(), C_ezy1.data(), C_ezy2.data(),
                       C_hx1.data(), C_hx2.data(), C_hy1.data(), C_hy2.data(),
                       rung, sigma_ex.data(), rho.data(),
                       Hx_present.data(), Hx_future.data(),
                       Hy_present.data(), Hy_future.data(),
                       Ezx_present.data(), Ezx_future.data(),
                       Ezy_present.data(), Ezy_future.data(),
                       Ez_present.data(), Ez_future.data(),
                       Ez_max.data(), SAR.data());

    // Save 3 radial slices (0 deg, 90 deg, 45 deg) without clamping
    double dx = (Config::x_end - Config::x_start) / (Config::Nx_points - 1);
    double dy = (Config::y_end - Config::y_start) / (Config::Ny_points - 1);
    double x_center = Config::x_start + (Config::Nx_points - 1) * dx / 2.0;
    double y_center = Config::y_start + (Config::Ny_points - 1) * dy / 2.0;

    std::ofstream out("FDTD_homogeneous_verify_2D.csv");
    out << std::setprecision(10);
    out << "slice,x,y,r,Ez_max,SAR\n";

    auto write_point = [&](const std::string& label, int i, int j) {
        int idx = i * Config::Ny_points + j;
        double x = Config::x_start + i * dx;
        double y = Config::y_start + j * dy;
        double r = std::sqrt((x - x_center) * (x - x_center) + (y - y_center) * (y - y_center));
        out << label << "," << x << "," << y << "," << r << ","
            << Ez_max[idx] << "," << SAR[idx] << "\n";
    };

    // 1. Horizontal diameter (0 deg / 180 deg)
    int j_mid = Config::Ny_points / 2;
    for (int i = 0; i < Config::Nx_points; i++) {
        write_point("horizontal_0deg", i, j_mid);
    }

    // 2. Vertical diameter (90 deg / 270 deg)
    int i_mid = Config::Nx_points / 2;
    for (int j = 0; j < Config::Ny_points; j++) {
        write_point("vertical_90deg", i_mid, j);
    }

    // 3. Diagonal diameter (45 deg / 225 deg)
    for (int i = 0; i < Config::Nx_points; i++) {
        write_point("diagonal_45deg", i, i);
    }

    out.close();
    std::cout << "2D verification completed. Saved to FDTD_homogeneous_verify_2D.csv\n";

    return 0;
}