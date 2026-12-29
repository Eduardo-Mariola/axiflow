#include "solver.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace axiflow {

Solver::Solver(Config c) : c_(std::move(c)) {
    const int nx = c_.nx, ny = c_.ny;
    if (nx < 4 || ny < 4) throw std::invalid_argument("grid needs at least 4x4 cells");
    dx_ = (c_.x1 - c_.x0) / nx;
    dy_ = c_.height / ny;
    rc_.resize(ny); rf_.resize(ny + 1);
    for (int j = 0; j < ny; ++j) rc_[j] = c_.axisymmetric ? (j + 0.5) * dy_ : 1.0;
    for (int j = 0; j <= ny; ++j) rf_[j] = c_.axisymmetric ? j * dy_ : 1.0;

    fluid_.assign(std::size_t(nx) * ny, 1);
    if (c_.wall)
        for (int i = 0; i < nx; ++i)
            for (int j = 0; j < ny; ++j) fluid_[pc(i, j)] = yc(j) < c_.wall(xc(i));

    const std::size_t nu = std::size_t(nx + 1) * ny, nv = std::size_t(nx) * (ny + 1);
    au_.assign(nu, 0); av_.assign(nv, 0);
    for (int i = 1; i < nx; ++i)
        for (int j = 0; j < ny; ++j) au_[ui(i, j)] = fluid(i - 1, j) && fluid(i, j);
    for (int i = 0; i < nx; ++i)
        for (int j = 1; j < ny; ++j) av_[vi(i, j)] = fluid(i, j - 1) && fluid(i, j);
    u_.assign(nu, 0); v_.assign(nv, 0); p_.assign(fluid_.size(), 0);
    auto size = [](Eq& q, std::size_t n) {
        for (auto* a : {&q.e, &q.w, &q.n, &q.s, &q.p, &q.b, &q.d}) a->assign(n, 0.0); };
    size(equ_, nu); size(eqv_, nv);

    if (c_.through_flow) {
        for (int j = 0; j < ny; ++j) if (fluid(0, j)) u_[ui(0, j)] = c_.inlet(yc(j));
        if (c_.flow_rate > 0) {
            const double k = c_.flow_rate / flow_rate(0);
            for (int j = 0; j < ny; ++j) u_[ui(0, j)] *= k;
        }
        q_in_ = flow_rate(0);
        // Initial guess: plug flow carrying the inlet flow rate through every section.
        for (int i = 1; i <= nx; ++i) {
            const int ic = std::min(i, nx - 1);
            double area = 0;
            for (int j = 0; j < ny; ++j)
                if (fluid(i - 1, j) && fluid(ic, j)) area += rc_[j] * dy_;
            if (c_.axisymmetric) area *= 2 * 3.14159265358979323846;
            for (int j = 0; j < ny; ++j)
                if (fluid(i - 1, j) && fluid(ic, j)) u_[ui(i, j)] = q_in_ / area;
        }
    }
    ps_.build(nx, ny, fluid_);
}

double Solver::flow_rate(int i) const {
    double q = 0;
    for (int j = 0; j < c_.ny; ++j) q += u_[ui(i, j)] * rc_[j] * dy_;
    return c_.axisymmetric ? 2 * 3.14159265358979323846 * q : q;
}

// Each cell face contributes: upwind convection + diffusion implicitly, and the
// (central - upwind) difference explicitly, so the converged result is second order.
void Solver::assemble_u() {
    const int nx = c_.nx, ny = c_.ny;
    const double rho = c_.rho, mu = c_.mu;
    for (int i = 1; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            const int k = ui(i, j);
            if (!au_[k]) continue;
            const double ax = rc_[j] * dy_, uP = u_[k];
            const double Fe = rho * 0.5 * (uP + u_[k + ny]) * ax;
            const double Fw = rho * 0.5 * (uP + u_[k - ny]) * ax;
            const double Fn = rho * 0.5 * (v_[vi(i - 1, j + 1)] + v_[vi(i, j + 1)]) * rf_[j + 1] * dx_;
            const double Fs = rho * 0.5 * (v_[vi(i - 1, j)] + v_[vi(i, j)]) * rf_[j] * dx_;
            const double Dx = mu * ax / dx_;
            const double Dn = mu * rf_[j + 1] * dx_ / dy_, Ds = mu * rf_[j] * dx_ / dy_;
            double e = Dx + std::max(-Fe, 0.0), w = Dx + std::max(Fw, 0.0), n = 0, s = 0;
            double b = 0, wall = 0;
            auto defer = [&](double F, double other, double sign) {  // F outward when sign = +1
                if (c_.central) b -= sign * F * (0.5 * (uP + other) - (sign * F > 0 ? uP : other)); };
            defer(Fe, u_[k + ny], 1); defer(Fw, u_[k - ny], -1);
            if (j + 1 < ny && au_[k + 1]) {
                n = Dn + std::max(-Fn, 0.0); defer(Fn, u_[k + 1], 1);
            } else {
                wall += 2 * Dn;
                if (j + 1 == ny) b += 2 * Dn * c_.lid_velocity;
            }
            if (j > 0) {
                if (au_[k - 1]) { s = Ds + std::max(Fs, 0.0); defer(Fs, u_[k - 1], -1); }
                else wall += 2 * Ds;
            } else if (!c_.axisymmetric) wall += 2 * Ds;
            const double sum = e + w + n + s, aP = (sum + wall) / c_.alpha_u;
            b += ax * (p_[pc(i - 1, j)] - p_[pc(i, j)]) + (1 - c_.alpha_u) * aP * uP;
            equ_.e[k] = e; equ_.w[k] = w; equ_.n[k] = n; equ_.s[k] = s;
            equ_.p[k] = aP; equ_.b[k] = b; equ_.d[k] = ax / (aP - sum);
        }
}

void Solver::assemble_v() {
    const int nx = c_.nx, ny = c_.ny, st = ny + 1;
    const double rho = c_.rho, mu = c_.mu;
    for (int i = 0; i < nx; ++i)
        for (int j = 1; j < ny; ++j) {
            const int k = vi(i, j);
            if (!av_[k]) continue;
            const double ay = rf_[j] * dx_, vP = v_[k];
            const double Fe = rho * 0.5 * (u_[ui(i + 1, j - 1)] * rc_[j - 1] + u_[ui(i + 1, j)] * rc_[j]) * dy_;
            const double Fw = rho * 0.5 * (u_[ui(i, j - 1)] * rc_[j - 1] + u_[ui(i, j)] * rc_[j]) * dy_;
            const double Fn = rho * 0.5 * (vP * rf_[j] + v_[k + 1] * rf_[j + 1]) * dx_;
            const double Fs = rho * 0.5 * (vP * rf_[j] + v_[k - 1] * rf_[j - 1]) * dx_;
            const double Dx = mu * rf_[j] * dy_ / dx_;
            const double Dn = mu * rc_[j] * dx_ / dy_, Ds = mu * rc_[j - 1] * dx_ / dy_;
            double e = 0, w = 0, n = Dn + std::max(-Fn, 0.0), s = Ds + std::max(Fs, 0.0);
            double b = 0, wall = 0;
            auto defer = [&](double F, double other, double sign) {
                if (c_.central) b -= sign * F * (0.5 * (vP + other) - (sign * F > 0 ? vP : other)); };
            defer(Fn, v_[k + 1], 1); defer(Fs, v_[k - 1], -1);
            if (i + 1 < nx) {
                if (av_[k + st]) { e = Dx + std::max(-Fe, 0.0); defer(Fe, v_[k + st], 1); }
                else wall += 2 * Dx;
            } else if (!c_.through_flow) wall += 2 * Dx;   // outlet: dv/dx = 0
            if (i > 0) {
                if (av_[k - st]) { w = Dx + std::max(Fw, 0.0); defer(Fw, v_[k - st], -1); }
                else wall += 2 * Dx;
            } else wall += 2 * Dx;                          // inlet: v = 0
            if (c_.axisymmetric) wall += mu * dx_ * dy_ / rf_[j];
            const double sum = e + w + n + s, aP = (sum + wall) / c_.alpha_u;
            b += ay * (p_[pc(i, j - 1)] - p_[pc(i, j)]) + (1 - c_.alpha_u) * aP * vP;
            eqv_.e[k] = e; eqv_.w[k] = w; eqv_.n[k] = n; eqv_.s[k] = s;
            eqv_.p[k] = aP; eqv_.b[k] = b; eqv_.d[k] = ay / (aP - sum);
        }
}

double Solver::residual(const Eq& q, const std::vector<double>& f, const std::vector<char>& act,
                        int rows, int st) const {
    double r = 0;
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < st; ++j) {
            const int k = i * st + j;
            if (!act[k]) continue;
            double s = q.b[k] - q.p[k] * f[k];
            if (i + 1 < rows) s += q.e[k] * f[k + st];
            if (i > 0) s += q.w[k] * f[k - st];
            if (j + 1 < st) s += q.n[k] * f[k + 1];
            if (j > 0) s += q.s[k] * f[k - 1];
            r += std::abs(s);
        }
    return r;
}

// Line Gauss-Seidel: solves each radial line exactly, marching downstream and back.
void Solver::sweep(const Eq& q, std::vector<double>& f, const std::vector<char>& act,
                   int rows, int st) const {
    std::vector<double> c(st), d(st);
    auto line = [&](int i) {
        double cp = 0, dp = 0;
        for (int j = 0; j < st; ++j) {
            const int k = i * st + j;
            if (!act[k]) { cp = 0; dp = f[k]; c[j] = cp; d[j] = dp; continue; }
            double b = q.b[k];
            if (i + 1 < rows) b += q.e[k] * f[k + st];
            if (i > 0) b += q.w[k] * f[k - st];
            const double m = 1 / (q.p[k] - q.s[k] * cp);
            dp = (b + q.s[k] * dp) * m; cp = q.n[k] * m;
            c[j] = cp; d[j] = dp;
        }
        double next = 0;
        for (int j = st - 1; j >= 0; --j) { next = d[j] + c[j] * next; f[i * st + j] = next; }
    };
    for (int i = 0; i < rows; ++i) line(i);
    for (int i = rows - 1; i >= 0; --i) line(i);
}

void Solver::set_outlet() {
    if (!c_.through_flow) return;
    const int n = c_.nx;
    for (int j = 0; j < c_.ny; ++j) u_[ui(n, j)] = fluid(n - 1, j) ? std::max(u_[ui(n - 1, j)], 0.0) : 0.0;
    const double k = q_in_ / flow_rate(n);
    for (int j = 0; j < c_.ny; ++j) u_[ui(n, j)] *= k;
}

double Solver::correct_pressure() {
    const int nx = c_.nx, ny = c_.ny;
    std::vector<double> ae(p_.size(), 0), an(p_.size(), 0), b(p_.size(), 0), pp(p_.size(), 0);
    double err = 0;
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            if (!fluid(i, j)) continue;
            const int c = pc(i, j);
            if (i + 1 < nx && au_[ui(i + 1, j)]) ae[c] = rc_[j] * dy_ * equ_.d[ui(i + 1, j)];
            if (j + 1 < ny && av_[vi(i, j + 1)]) an[c] = rf_[j + 1] * dx_ * eqv_.d[vi(i, j + 1)];
            b[c] = (u_[ui(i, j)] - u_[ui(i + 1, j)]) * rc_[j] * dy_
                 + (v_[vi(i, j)] * rf_[j] - v_[vi(i, j + 1)] * rf_[j + 1]) * dx_;
            err += std::abs(b[c]);
        }
    ps_.set_coefficients(ae, an);
    cg_iterations_ += ps_.solve(pp, b, 0.05, 40);
    for (int i = 1; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            const int k = ui(i, j);
            if (au_[k]) u_[k] += equ_.d[k] * (pp[pc(i - 1, j)] - pp[pc(i, j)]);
        }
    for (int i = 0; i < nx; ++i)
        for (int j = 1; j < ny; ++j) {
            const int k = vi(i, j);
            if (av_[k]) v_[k] += eqv_.d[k] * (pp[pc(i, j - 1)] - pp[pc(i, j)]);
        }
    for (std::size_t c = 0; c < p_.size(); ++c) p_[c] += pp[c];
    return err;
}

void Solver::start_from(const Solver& a) {
    const int nx = c_.nx, ny = c_.ny;
    auto cell = [](double x, double x0, double h, int n) { return std::clamp(int((x - x0) / h), 0, n - 1); };
    for (int i = 1; i < nx; ++i)
        for (int j = 0; j < ny; ++j)
            if (au_[ui(i, j)]) u_[ui(i, j)] = a.u_at(c_.x0 + i * dx_, yc(j));
    for (int i = 0; i < nx; ++i) {
        const int ia = cell(xc(i), a.c_.x0, a.dx_, a.c_.nx);
        for (int j = 0; j < ny; ++j) {
            const int ja = cell(yc(j), 0, a.dy_, a.c_.ny);
            if (fluid(i, j)) p_[pc(i, j)] = a.p(ia, ja);
            if (!av_[vi(i, j)]) continue;
            const double t = j * dy_ / a.dy_;
            const int jf = std::min(int(t), a.c_.ny - 1);
            v_[vi(i, j)] = a.v_face(ia, jf) * (1 - (t - jf)) + a.v_face(ia, jf + 1) * (t - jf);
        }
    }
    set_outlet();
}

Result Solver::run() {
    Result r;
    const auto t0 = std::chrono::steady_clock::now();
    const int nx = c_.nx, ny = c_.ny;
    const double flow = c_.through_flow
        ? (c_.axisymmetric ? q_in_ / (2 * 3.14159265358979323846) : q_in_)
        : std::abs(c_.lid_velocity) * c_.height;
    for (r.iterations = 1; r.iterations <= c_.max_iter; ++r.iterations) {
        assemble_u();
        assemble_v();
        double scale = 0;
        for (std::size_t k = 0; k < u_.size(); ++k) if (au_[k]) scale += equ_.p[k] * std::abs(u_[k]);
        r.momentum_residual = (residual(equ_, u_, au_, nx + 1, ny) + residual(eqv_, v_, av_, nx, ny + 1))
                            / std::max(scale, 1e-300);
        if (r.iterations == 1) r.momentum_residual = 1;
        if (!std::isfinite(r.momentum_residual)) break;
        if (r.momentum_residual < c_.tol && r.mass_residual < c_.tol) { r.converged = true; break; }
        sweep(equ_, u_, au_, nx + 1, ny);
        sweep(eqv_, v_, av_, nx, ny + 1);
        set_outlet();
        r.mass_residual = correct_pressure() / flow;
        if (c_.verbose && r.iterations % 100 == 0)
            std::printf("  it %5d  momentum %.2e  mass %.2e\n", r.iterations, r.momentum_residual, r.mass_residual);
    }
    r.cg_iterations = cg_iterations_;
    r.iterations = std::min(r.iterations, c_.max_iter);
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return r;
}

double Solver::u_at(double x, double y) const {
    const int nx = c_.nx, ny = c_.ny;
    y = std::abs(y);
    const double s = std::clamp((x - c_.x0) / dx_, 0.0, double(nx));
    const int i = std::min(int(s), nx - 1);
    auto radial = [&](int f) {
        const int cell = std::min(f, nx - 1);
        int top = 0;  // number of open cells in this section
        while (top < ny && fluid(cell, top) && (f == 0 || fluid(f - 1, top))) ++top;
        const double wall = top * dy_, t = y / dy_ - 0.5;
        if (y >= wall) return top == ny && y <= c_.height * (1 + 1e-12) ? c_.lid_velocity : 0.0;
        if (t < 0) {
            const double u0 = u_[ui(f, 0)];
            if (!c_.axisymmetric) return u0 * y / (0.5 * dy_);
            const double u1 = u_[ui(f, 1)];                 // parabola, zero slope on the axis
            return u0 + (u1 - u0) / (2 * dy_ * dy_) * (y * y - 0.25 * dy_ * dy_);
        }
        const int j = int(t);
        const double a = u_[ui(f, j)];
        if (j + 1 >= top) {
            const double uw = top == ny ? c_.lid_velocity : 0.0;
            return a + (uw - a) * (y - yc(j)) / (0.5 * dy_);
        }
        return a + (u_[ui(f, j + 1)] - a) * (t - j);
    };
    return radial(i) * (1 - (s - i)) + radial(i + 1) * (s - i);
}

double Solver::pressure_mean(double x) const {
    auto section = [&](int i) {
        double s = 0, a = 0;
        for (int j = 0; j < c_.ny; ++j) if (fluid(i, j)) { s += p_[pc(i, j)] * rc_[j]; a += rc_[j]; }
        return s / a; };
    const double s = std::clamp((x - c_.x0) / dx_ - 0.5, 0.0, c_.nx - 1.0);
    const int i = std::min(int(s), c_.nx - 2);
    return section(i) + (section(i + 1) - section(i)) * (s - i);
}

}  // namespace axiflow
