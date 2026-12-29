// Lid-driven cavity: cavity <Re> <n> <out.csv>
#include <cstdio>
#include <cstdlib>
#include "../src/solver.hpp"

int main(int argc, char** argv) {
    if (argc < 4) { std::puts("usage: cavity <Re> <n> <out.csv>"); return 2; }
    axiflow::Config c;
    c.nx = c.ny = std::atoi(argv[2]);
    c.lid_velocity = 1;
    c.mu = 1 / std::atof(argv[1]);
    c.alpha_u = 0.9;
    axiflow::Solver s(c);
    const auto r = s.run();
    std::printf("cavity Re=%s n=%d converged=%d it=%d mom=%.1e mass=%.1e time=%.2fs\n", argv[1], c.nx,
                r.converged, r.iterations, r.momentum_residual, r.mass_residual, r.seconds);
    std::FILE* f = std::fopen(argv[3], "w");
    if (!f) return 3;
    std::fprintf(f, "y,u\n");
    for (int k = 0; k <= 10000; ++k) std::fprintf(f, "%.4f,%.8f\n", k / 1e4, s.u_at(0.5, k / 1e4));
    std::fclose(f);
    return r.converged ? 0 : 1;
}
