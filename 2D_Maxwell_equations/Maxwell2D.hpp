#ifndef MAXWELL2D_HPP
#define MAXWELL2D_HPP

class Maxwell2D{
    public:

        // function to create grid 
        void create_grid(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey, double *sigma_mx,
        double *sigma_my, double *eps_r, double *rho);

        // function to compute coef variables for FDTD 
        void coef_val_electric(int Nx_points, int Ny_points, double *sigma_ex, double *sigma_ey, double *eps_r, double *C_ezx1,
            double *C_ezx2, double *C_ezy1, double *C_ezy2);

        void coef_val_magnetic(int Nx_points, int Ny_points, double *sigma_mx, double *sigma_my, double *C_hx1, double *C_hx2,
            double *C_hy1, double *C_hy2);

    private:
        // function to compute L2-norm
        double L2n_norm(double x, double y, double x_center, double y_center);
};



#endif