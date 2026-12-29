#include <algorithm>
#include <cmath>
#include "solver.hpp"

namespace axiflow {

void PressureSolver::build(int nx, int ny, const std::vector<char>& fluid) {
    levels_.clear();
    auto add = [&](int a, int b) {
        Level l;
        l.nx = a; l.ny = b;
        const std::size_t n = std::size_t(a) * b;
        l.fluid.assign(n, 0);
        l.ae.assign(n, 0); l.an.assign(n, 0); l.diag.assign(n, 0);
        l.x.assign(n, 0); l.b.assign(n, 0); l.r.assign(n, 0);
        levels_.push_back(std::move(l));
    };
    add(nx, ny);
    levels_[0].fluid = fluid;
    while (levels_.back().nx * levels_.back().ny > 16) {
        const Level f = levels_.back();
        add((f.nx + 1) / 2, (f.ny + 1) / 2);
        Level& g = levels_.back();
        for (int i = 0; i < f.nx; ++i)
            for (int j = 0; j < f.ny; ++j)
                if (f.fluid[i * f.ny + j]) g.fluid[(i / 2) * g.ny + j / 2] = 1;
    }
}

void PressureSolver::set_coefficients(const std::vector<double>& ae, const std::vector<double>& an) {
    levels_[0].ae = ae;
    levels_[0].an = an;
    for (std::size_t k = 0; k < levels_.size(); ++k) {
        Level& l = levels_[k];
        if (k > 0) {  // coarse conductance = sum of the fine ones crossing the coarse face
            const Level& f = levels_[k - 1];
            std::fill(l.ae.begin(), l.ae.end(), 0.0);
            std::fill(l.an.begin(), l.an.end(), 0.0);
            for (int i = 0; i < f.nx; ++i)
                for (int j = 0; j < f.ny; ++j) {
                    const int c = (i / 2) * l.ny + j / 2;
                    if (i % 2) l.ae[c] += f.ae[i * f.ny + j];
                    if (j % 2) l.an[c] += f.an[i * f.ny + j];
                }
        }
        for (int i = 0; i < l.nx; ++i)
            for (int j = 0; j < l.ny; ++j) {
                const int c = i * l.ny + j;
                double d = l.ae[c] + l.an[c];
                if (i > 0) d += l.ae[c - l.ny];
                if (j > 0) d += l.an[c - 1];
                l.diag[c] = d;
            }
    }
}

void PressureSolver::apply(const Level& l, const std::vector<double>& x, std::vector<double>& y) const {
    for (int i = 0; i < l.nx; ++i)
        for (int j = 0; j < l.ny; ++j) {
            const int c = i * l.ny + j;
            double s = l.diag[c] * x[c];
            if (i + 1 < l.nx) s -= l.ae[c] * x[c + l.ny];
            if (i > 0) s -= l.ae[c - l.ny] * x[c - l.ny];
            if (j + 1 < l.ny) s -= l.an[c] * x[c + 1];
            if (j > 0) s -= l.an[c - 1] * x[c - 1];
            y[c] = s;
        }
}

void PressureSolver::relax(Level& l, int first) const {
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < l.nx; ++i)
            for (int j = (i + first + k) % 2; j < l.ny; j += 2) {
                const int c = i * l.ny + j;
                if (l.diag[c] <= 0) continue;
                double s = l.b[c];
                if (i + 1 < l.nx) s += l.ae[c] * l.x[c + l.ny];
                if (i > 0) s += l.ae[c - l.ny] * l.x[c - l.ny];
                if (j + 1 < l.ny) s += l.an[c] * l.x[c + 1];
                if (j > 0) s += l.an[c - 1] * l.x[c - 1];
                l.x[c] = s / l.diag[c];
            }
}

void PressureSolver::cycle(std::size_t k, bool fresh) {
    Level& l = levels_[k];
    if (fresh) std::fill(l.x.begin(), l.x.end(), 0.0);
    if (k + 1 == levels_.size()) {
        for (int s = 0; s < 10; ++s) relax(l, 0);
        for (int s = 0; s < 10; ++s) relax(l, 1);
        return;
    }
    relax(l, 0);
    relax(l, 0);
    Level& g = levels_[k + 1];
    std::vector<double>& r = l.r;
    apply(l, l.x, r);
    std::fill(g.b.begin(), g.b.end(), 0.0);
    for (int i = 0; i < l.nx; ++i)
        for (int j = 0; j < l.ny; ++j)
            g.b[(i / 2) * g.ny + j / 2] += l.b[i * l.ny + j] - r[i * l.ny + j];
    cycle(k + 1, true);
    if (k + 2 < levels_.size()) cycle(k + 1, false);  // W-cycle: aggregation needs it to stay grid independent
    // Piecewise-constant aggregation under-corrects; a fixed over-correction keeps symmetry.
    const double over = 1.5;
    for (int i = 0; i < l.nx; ++i)
        for (int j = 0; j < l.ny; ++j)
            if (l.diag[i * l.ny + j] > 0) l.x[i * l.ny + j] += over * g.x[(i / 2) * g.ny + j / 2];
    relax(l, 1);
    relax(l, 1);
}

void PressureSolver::remove_mean(std::vector<double>& x) const {
    const Level& l = levels_[0];
    double s = 0; int n = 0;
    for (std::size_t c = 0; c < x.size(); ++c) if (l.diag[c] > 0) { s += x[c]; ++n; }
    for (std::size_t c = 0; c < x.size(); ++c) x[c] = l.diag[c] > 0 ? x[c] - s / n : 0.0;
}

int PressureSolver::solve(std::vector<double>& x, std::vector<double> b, double reduction, int max_iter) {
    Level& l = levels_[0];
    const std::size_t n = b.size();
    auto dot = [n](const std::vector<double>& a, const std::vector<double>& c) {
        double s = 0; for (std::size_t i = 0; i < n; ++i) s += a[i] * c[i]; return s; };
    remove_mean(b);  // all-Neumann problem: solvable only for a zero-sum source
    std::fill(x.begin(), x.end(), 0.0);
    std::vector<double> r = b, z(n), d(n, 0.0), q(n);
    const double r0 = std::sqrt(dot(r, r));
    if (r0 == 0) return 0;
    double rz_old = 1;
    int it = 0;
    while (it < max_iter) {
        ++it;
        l.b = r;
        cycle(0, true);
        z = l.x;
        remove_mean(z);
        const double rz = dot(r, z), beta = it == 1 ? 0.0 : rz / rz_old;
        for (std::size_t i = 0; i < n; ++i) d[i] = z[i] + beta * d[i];
        apply(l, d, q);
        const double a = rz / dot(d, q);
        for (std::size_t i = 0; i < n; ++i) { x[i] += a * d[i]; r[i] -= a * q[i]; }
        rz_old = rz;
        if (std::sqrt(dot(r, r)) < reduction * r0) break;
    }
    return it;
}

}  // namespace axiflow
