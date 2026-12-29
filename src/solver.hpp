// axiflow - steady, laminar, incompressible flow on a staggered grid.
// Finite volumes + SIMPLEC; pressure correction by multigrid-preconditioned CG.
// x = axial / horizontal, y = radial / vertical. Planar when axisymmetric = false.
#pragma once
#include <functional>
#include <vector>

namespace axiflow {

struct Config {
    int nx = 64, ny = 64;
    double x0 = 0, x1 = 1, height = 1;      // domain [x0,x1] x [0,height]
    double rho = 1, mu = 0.01;
    bool axisymmetric = false;
    bool through_flow = false;              // inlet at x0, outlet at x1 (else closed box)
    double lid_velocity = 0;                // closed box only: wall speed at y = height
    std::function<double(double)> inlet;    // u(y) at x0
    double flow_rate = 0;                   // > 0: rescale the inlet to this volume flow
    std::function<double(double)> wall;     // wall height at x; empty = constant height
    double alpha_u = 0.8;                   // momentum under-relaxation
    bool central = true;                    // central differencing (deferred) or 1st-order upwind
    int max_iter = 5000;
    double tol = 1e-7;                      // on scaled momentum and mass residuals
    bool verbose = false;
};

struct Result {
    bool converged = false;
    int iterations = 0;
    double momentum_residual = 0, mass_residual = 0, seconds = 0;
    long cg_iterations = 0;
};

// Multigrid by 2x2 cell aggregation, used as a CG preconditioner.
class PressureSolver {
public:
    void build(int nx, int ny, const std::vector<char>& fluid);
    // ae[c]: conductance to the east neighbour, an[c]: to the north neighbour.
    void set_coefficients(const std::vector<double>& ae, const std::vector<double>& an);
    int solve(std::vector<double>& x, std::vector<double> b, double reduction, int max_iter);

private:
    struct Level {
        int nx = 0, ny = 0;
        std::vector<char> fluid;
        std::vector<double> ae, an, diag, x, b, r;
    };
    void apply(const Level& l, const std::vector<double>& x, std::vector<double>& y) const;
    void relax(Level& l, int first_colour) const;
    void cycle(std::size_t k, bool fresh);
    void remove_mean(std::vector<double>& x) const;
    std::vector<Level> levels_;
};

class Solver {
public:
    explicit Solver(Config c);
    Result run();
    void start_from(const Solver& coarse);       // initial guess from a coarser solution

    const Config& config() const { return c_; }
    double dx() const { return dx_; }
    double dy() const { return dy_; }
    double xc(int i) const { return c_.x0 + (i + 0.5) * dx_; }
    double yc(int j) const { return (j + 0.5) * dy_; }
    bool fluid(int i, int j) const { return fluid_[pc(i, j)] != 0; }
    double u_face(int i, int j) const { return u_[ui(i, j)]; }
    double v_face(int i, int j) const { return v_[vi(i, j)]; }
    double p(int i, int j) const { return p_[pc(i, j)]; }
    double u_at(double x, double y) const;       // bilinear, aware of walls and symmetry axis
    double pressure_mean(double x) const;        // area-weighted section average
    double flow_rate(int face) const;            // volume flow through u-face `face`

private:
    int pc(int i, int j) const { return i * c_.ny + j; }
    int ui(int i, int j) const { return i * c_.ny + j; }
    int vi(int i, int j) const { return i * (c_.ny + 1) + j; }
    struct Eq { std::vector<double> e, w, n, s, p, b, d; };
    void assemble_u();
    void assemble_v();
    double residual(const Eq& q, const std::vector<double>& f, const std::vector<char>& act,
                    int rows, int stride) const;
    void sweep(const Eq& q, std::vector<double>& f, const std::vector<char>& act,
               int rows, int stride) const;
    void set_outlet();
    double correct_pressure();
    long cg_iterations_ = 0;

    Config c_;
    double dx_, dy_, q_in_ = 0;
    std::vector<double> rc_, rf_;
    std::vector<char> fluid_, au_, av_;
    std::vector<double> u_, v_, p_;
    Eq equ_, eqv_;
    PressureSolver ps_;
};

}  // namespace axiflow
