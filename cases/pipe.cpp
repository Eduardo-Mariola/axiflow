// Hagen-Poiseuille pipe flow, exact solution known. Fails unless the error drops at 2nd order.
#include <cmath>
#include <cstdio>
#include "../src/solver.hpp"

int main() {
    double previous = 0, order = 0;
    bool ok = true;
    for (int n : {8, 16, 32}) {
        axiflow::Config c;
        c.axisymmetric = c.through_flow = true;
        c.ny = n; c.nx = 4 * n; c.x1 = 8; c.mu = 0.02;      // Re = 100 on diameter
        c.inlet = [](double y) { return 2 * (1 - y * y); };
        c.flow_rate = 3.14159265358979323846;
        axiflow::Solver s(c);
        const auto r = s.run();
        const double dpdx = (s.pressure_mean(4) - s.pressure_mean(7)) / 3;
        const double e_dp = std::abs(dpdx / (8 * c.mu) - 1), e_u = std::abs(s.u_at(6, 0) / 2 - 1);
        order = previous > 0 ? std::log2(previous / e_dp) : 0;
        std::printf("pipe n=%2d converged=%d it=%d  dp/dx error %.3e (order %.2f)  centreline error %.3e\n",
                    n, r.converged, r.iterations, e_dp, order, e_u);
        ok = ok && r.converged;
        previous = e_dp;
    }
    return ok && order > 1.8 ? 0 : 1;
}
