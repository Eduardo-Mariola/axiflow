// FDA benchmark nozzle, throat Re = 500: fda_nozzle <sudden|conical> <finest ny> <out_prefix> [upwind]
// sudden : cone -> throat -> sudden expansion at z = 0
// conical: sudden contraction -> throat -> conical diffuser (Venturi-like), see README for z origin
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include "../src/solver.hpp"

static bool write(const axiflow::Solver& s, const axiflow::Config& c, const std::string& name) {
    std::FILE* f = std::fopen((name + "_axis.csv").c_str(), "w");
    if (!f) return false;
    std::fprintf(f, "z,u,p,wall\n");
    const double pout = s.pressure_mean(0.2);
    for (int k = 0; k <= 1300; ++k) {
        const double z = -0.110 + k * 2.5e-4;
        std::fprintf(f, "%.6f,%.8f,%.6f,%.6f\n", z, s.u_at(z, 0), s.pressure_mean(z) - pout, c.wall(z));
    }
    std::fclose(f);
    f = std::fopen((name + "_profiles.csv").c_str(), "w");
    if (!f) return false;
    std::fprintf(f, "z,r,u\n");
    for (int k = -110; k <= 120; ++k)                       // every 1 mm; the PIV stations are multiples of it
        for (int m = 0; m <= 120; ++m)
            std::fprintf(f, "%.6f,%.6f,%.8f\n", k * 1e-3, m * 5e-5, s.u_at(k * 1e-3, m * 5e-5));
    std::fclose(f);
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) { std::puts("usage: fda_nozzle <sudden|conical> <finest ny> <out_prefix> [upwind]"); return 2; }
    const bool sudden = std::string(argv[1]) == "sudden";
    const double R = 0.006, Rt = 0.002, Lt = 0.040, slope = std::tan(10 * 3.14159265358979323846 / 180);
    const double Lc = (R - Rt) / slope;                     // 22.685 mm, 20 degree full angle
    axiflow::Config c;
    c.axisymmetric = c.through_flow = true;
    c.rho = 1056; c.mu = 0.0035; c.flow_rate = 5.20624e-6;
    c.height = R;
    c.x0 = -0.120; c.x1 = 0.240;
    c.inlet = [=](double y) { return 1 - y * y / (R * R); };
    c.wall = [=](double z) {
        const double a = sudden ? -z : z;                   // distance upstream of the sudden step
        if (a <= 0) return R;
        if (a <= Lt) return Rt;
        return a <= Lt + Lc ? Rt + (a - Lt) * slope : R; };
    c.central = argc < 5;
    c.tol = 1e-5;
    c.alpha_u = 0.9;                                        // 0.95 stalls on the coarse grid

    const int finest = std::atoi(argv[2]);
    std::unique_ptr<axiflow::Solver> previous;
    bool ok = true;
    for (c.ny = 24; c.ny <= finest; c.ny *= 2) {            // each grid starts from the coarser one
        c.nx = 30 * c.ny;                                   // dx = 2 dy; throat radius = ny / 3 cells
        auto s = std::make_unique<axiflow::Solver>(c);
        if (previous) s->start_from(*previous);
        const auto r = s->run();
        std::printf("%s ny=%d cells=%d converged=%d it=%d cg=%ld mom=%.1e mass=%.1e time=%.1fs\n", argv[1], c.ny,
                    c.nx * c.ny, r.converged, r.iterations, r.cg_iterations, r.momentum_residual, r.mass_residual, r.seconds);
        std::fflush(stdout);
        ok = ok && r.converged && write(*s, c, std::string(argv[3]) + "_" + std::to_string(c.ny));
        previous = std::move(s);
    }
    return ok ? 0 : 1;
}
