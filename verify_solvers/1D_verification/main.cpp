#include "Maxwell1D.hpp"
#include "Config.hpp"
#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>

int main() {
    Maxwell1D solver;

    int N_total = Config::L_pml + Config::N_points + Config::R_pml + 2 * Config::empty_space;
    int tissue_start = Config::L_pml + Config::empty_space;
    int tissue_end   = Config::L_pml + Config::empty_space + Config::N_points;

    std::vector<double> E_present(N_total, 0.0);
    std::vector<double> E_future(N_total, 0.0);
    std::vector<double> E_max(N_total, 0.0);
    std::vector<double> H_present(N_total, 0.0);
    std::vector<double> H_future(N_total, 0.0);
    std::vector<double> X(N_total, 0.0);

    std::vector<double> C_ea(N_total, 0.0);
    std::vector<double> C_eb(N_total, 0.0);
    std::vector<double> C_ha(N_total, 0.0);
    std::vector<double> C_hb(N_total, 0.0);

    std::vector<double> eps_r(N_total, 0.0);
    std::vector<double> SAR(N_total, 0.0);
    std::vector<double> rho(N_total, 0.0);
    std::vector<double> cond_e(N_total, 0.0);
    std::vector<double> cond_m(N_total, 0.0);

    solver.conductivity_terms(cond_e.data(), cond_m.data(), eps_r.data(), rho.data());

    solver.coef_values(N_total, C_ea.data(), C_eb.data(), C_ha.data(), C_hb.data(),
                       Config::eps_0, Config::mu_0, Config::x_start, Config::x_end, Config::c,
                       cond_e.data(), cond_m.data(), eps_r.data());

    solver.FDTD_solver(Config::T_total, N_total, Config::x_start, Config::x_end,
                       X.data(), E_present.data(), E_future.data(),
                       H_present.data(), H_future.data(), Config::c,
                       C_ea.data(), C_eb.data(), C_ha.data(), C_hb.data(),
                       Config::freq, cond_e.data(), SAR.data(), rho.data(),
                       E_max.data());

    for (int i = 0; i < N_total; i++) {
        if (i < tissue_start || i >= tissue_end) {
            SAR[i] = 0.0;
        }
    }

    // Use the exact same dx as the FDTD solver
    double dx = (Config::x_end - Config::x_start) / (N_total - 1);

    std::ofstream out_file("FDTD_homogeneous_verify_1D.csv");
    out_file << std::setprecision(10);
    out_file << "x,E,E_max,H,SAR\n";

    for (int i = 0; i < N_total; i++) {
        double x_coord = Config::x_start + i * dx;
        out_file << x_coord << ","
                 << E_future[i] << ","
                 << E_max[i] << ","
                 << H_future[i] << ","
                 << SAR[i] << "\n";
    }

    out_file.close();
    std::cout << "Verification simulation completed. Saved to FDTD_homogeneous_verify_1D.csv\n";

    return 0;
}