#ifndef MAXWELL2D_HPP
#define MAXWELL2D_HPP

class Maxwell2D{
    public:
        void create_grid(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey, double *sigma_mx,
        double *sigma_my, double *eps_r, double *rho);

    private:
        // function to compute L2-norm
        double L2n_norm(double x, double y, double x_center, double y_center);
};



#endif