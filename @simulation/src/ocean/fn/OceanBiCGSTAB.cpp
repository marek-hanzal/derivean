#include "ocean/fn/OceanInternal.hpp"

#include "core/service/Workers.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::ocean {
namespace {

// Fixed-block deterministic dot product: 1-vs-N worker bit-exact.
double detDot(const std::vector<double>& a, const std::vector<double>& b,
              std::vector<double>& partial, core::Workers* workers) {
    constexpr int Block = 256;
    const int n = int(a.size());
    const int blocks = (n + Block - 1) / Block;
    partial.resize(size_t(blocks));
    auto eval = [&](int bIdx, int bEnd) {
        for (int bi = bIdx; bi < bEnd; ++bi) {
            const int s = bi * Block;
            const int e = std::min(n, s + Block);
            double acc = 0.0;
            for (int i = s; i < e; ++i) acc += a[size_t(i)] * b[size_t(i)];
            partial[size_t(bi)] = acc;
        }
    };
    if (workers && n >= 1024) workers->parallelFor(blocks, eval, 4);
    else eval(0, blocks);
    double sum = 0.0;
    for (int bi = 0; bi < blocks; ++bi) sum += partial[size_t(bi)];
    return sum;
}

} // namespace

// Right-preconditioned Jacobi-BiCGSTAB (van der Vorst 1992) for the non-symmetric
// Stommel + Godfrey island-rule M-matrix system.
OceanBiCGSTABResult solveOceanBiCGSTAB(const OceanLinearOp& op, const std::vector<double>& rhs,
                                       std::vector<double>& x, core::Workers* workers) {
    const size_t n = size_t(op.dim);
    x.assign(n, 0.0);
    std::vector<double> r = rhs, rHat = rhs;
    std::vector<double> p(n, 0.0), v(n, 0.0), y(n, 0.0), s(n, 0.0), z(n, 0.0), t(n, 0.0), partial;
    const auto& invDiag = *op.invDiag;
    const double normB = std::sqrt(detDot(rhs, rhs, partial, workers));
    if (normB <= 1.0e-300) return {true, 0, 0.0};
    // Normalize RHS to unit L2 norm so all breakdown checks are completely scale-invariant
    // (wind-stress curl RHS is ~1e-13 s^-2, so unscaled ||t||^2 would fall below 1e-30).
    const double invNormB = 1.0 / normB;
    for (size_t i = 0; i < n; ++i) r[i] = rHat[i] = rhs[i] * invNormB;

    constexpr double Tol = 1.0e-8;
    // Krylov condition number scales with linear basin diameter O(sqrt(N)); scale iteration cap
    // smoothly with mesh size (zero grid.level branching) and track the best iterate against spikes.
    const int maxIters = std::max(400, int(16.0 * std::sqrt(double(n))));
    constexpr int MaxRestarts = 16;
    std::vector<double> bestX(n, 0.0);
    double rho = 1.0, alpha = 1.0, omega = 1.0, relRes = 1.0, bestRes = 1.0;
    int restarts = 0;

    auto restart = [&]() {
        rHat = r;
        std::fill(p.begin(), p.end(), 0.0);
        std::fill(v.begin(), v.end(), 0.0);
        rho = 1.0;
        alpha = 1.0;
        omega = 1.0;
        ++restarts;
    };
    auto finish = [&](bool conv, int iter, double res) {
        if (!std::isfinite(res) || bestRes < res) { x = bestX; res = bestRes; conv = (res <= 1.0e-6); }
        for (size_t i = 0; i < n; ++i) x[i] *= normB;
        return OceanBiCGSTABResult{conv, iter, res};
    };

    for (int iter = 1; iter <= maxIters; ++iter) {
        const double rhoNew = detDot(rHat, r, partial, workers);
        if (std::abs(rhoNew) <= 1.0e-30) {
            if (restarts >= MaxRestarts) return finish(relRes <= 1.0e-6, iter, relRes);
            restart();
            continue;
        }
        const double beta = (iter == 1 || omega == 0.0) ? 0.0 : (rhoNew / rho) * (alpha / omega);
        for (size_t i = 0; i < n; ++i) {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
            y[i] = invDiag[i] * p[i];
        }
        op.applyFn(op.ctx, y, v, workers);
        const double rHatV = detDot(rHat, v, partial, workers);
        if (std::abs(rHatV) <= 1.0e-30) {
            if (restarts >= MaxRestarts) return finish(relRes <= 1.0e-6, iter, relRes);
            restart();
            continue;
        }
        alpha = rhoNew / rHatV;
        for (size_t i = 0; i < n; ++i) s[i] = r[i] - alpha * v[i];
        const double normS = std::sqrt(detDot(s, s, partial, workers));
        if (normS <= Tol) {
            for (size_t i = 0; i < n; ++i) x[i] += alpha * y[i];
            bestRes = normS;
            bestX = x;
            return finish(true, iter, normS);
        }
        for (size_t i = 0; i < n; ++i) z[i] = invDiag[i] * s[i];
        op.applyFn(op.ctx, z, t, workers);
        const double tt = detDot(t, t, partial, workers);
        omega = tt > 1.0e-30 ? detDot(t, s, partial, workers) / tt : 0.0;
        for (size_t i = 0; i < n; ++i) {
            x[i] += alpha * y[i] + omega * z[i];
            r[i] = s[i] - omega * t[i];
        }
        rho = rhoNew;
        relRes = std::sqrt(detDot(r, r, partial, workers));
        if (relRes < bestRes) {
            bestRes = relRes;
            bestX = x;
        }
        if (relRes <= Tol) return finish(true, iter, relRes);
        if (std::abs(omega) <= 1.0e-30 || (!std::isfinite(relRes) || relRes > 1.0e6 * bestRes)) {
            if (restarts >= MaxRestarts) return finish(relRes <= 1.0e-6, iter, relRes);
            if (!std::isfinite(relRes) || relRes > 1.0e6 * bestRes) {
                x = bestX;
                op.applyFn(op.ctx, x, v, workers);
                for (size_t i = 0; i < n; ++i) r[i] = rhs[i] * invNormB - v[i];
                relRes = std::sqrt(detDot(r, r, partial, workers));
            }
            restart();
        }
    }
    return finish(relRes <= 1.0e-6, maxIters, relRes);
}

} // namespace derivean::ocean
