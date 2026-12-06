#include "glaciology/fn/ShallowIceImplicit.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::glaciology {
namespace {

double detDot(const std::vector<double>& a, const std::vector<double>& b,
              std::vector<double>& partial, core::Workers* workers) {
    constexpr int Block = 256;
    const int n = int(a.size());
    const int blocks = (n + Block - 1) / Block;
    partial.resize(size_t(blocks));
    auto eval = [&](int b0, int b1) {
        for (int bi = b0; bi < b1; ++bi) {
            const int s = bi * Block, e = std::min(n, s + Block);
            double acc = 0.0;
            for (int i = s; i < e; ++i) acc += a[size_t(i)] * b[size_t(i)];
            partial[size_t(bi)] = acc;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(blocks, eval, 4); else eval(0, blocks);
    double sum = 0.0;
    for (int bi = 0; bi < blocks; ++bi) sum += partial[size_t(bi)];
    return sum;
}

} // namespace

ShallowIceImplicitResult solveShallowIceImplicitStep(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                                                     std::span<const uint8_t> oceanWet, double seaLevelM,
                                                     double dtSub, ShallowIceScratch& sc, core::Workers* workers,
                                                     int maxIters, std::span<const double> waterSurfaceM,
                                                     std::span<const double> lakeCapM2) {
    const size_t n = size_t(grid.cells);
    const bool hasWet = oceanWet.size() == n;
    const bool hasWaterSurf = waterSurfaceM.size() == n;
    const bool hasLakeCap = lakeCapM2.size() == n;
    const auto isCoupledLake = [&](size_t idx) noexcept {
        return hasWet && oceanWet[idx] != 0 && hasLakeCap && lakeCapM2[idx] > 0.0;
    };
    const double invDt = 1.0 / dtSub;
    sc.rhs.resize(n); sc.sol.resize(n); sc.res.resize(n);
    sc.z.resize(n); sc.p.resize(n); sc.ap.resize(n); sc.invDiag.resize(n);

    // Assemble diagonal and RHS of strictly SPD M-matrix (A_i / dt + L_C) x = (A_i / dt) xPrev + f_bed.
    // Closed freshwater lakes (lakeCapM2 > 0) enter symmetrically with storage A_eff / (r * dt).
    auto assemble = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const bool wetI = hasWet && oceanWet[i] != 0;
            const bool lakeI = isCoupledLake(i);
            if (wetI && !lakeI) {
                sc.rhs[i] = 0.0; sc.sol[i] = 0.0; sc.invDiag[i] = 1.0;
                continue;
            }
            const double bi = double(bedElevationM[i]);
            double cSum = 0.0, bedRhs = 0.0;
            const uint8_t deg = grid.degree[i];
            if (lakeI) {
                const double capOverDt = lakeCapM2[i] * invDt;
                const double wPrev = std::max(0.0, (hasWaterSurf ? waterSurfaceM[i] : seaLevelM) - bi);
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    if (hasWet && oceanWet[nb] != 0) continue;
                    const double ce = sc.edgeCalvingM2Yr[size_t(grid.cellEdges[i][k])];
                    if (ce <= 0.0) continue;
                    cSum += ce;
                    bedRhs += ce * (double(bedElevationM[nb]) - bi);
                }
                sc.invDiag[i] = 1.0 / (capOverDt + cSum);
                sc.rhs[i] = capOverDt * wPrev + bedRhs;
                sc.sol[i] = wPrev;
                continue;
            }
            const double aOverDt = grid.area[i] * invDt;
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t eIdx = size_t(grid.cellEdges[i][k]);
                const size_t nb = size_t(grid.neighbors[i][k]);
                const bool nbWet = hasWet && oceanWet[nb] != 0;
                const double ce = nbWet ? sc.edgeCalvingM2Yr[eIdx] : sc.edgeConductanceM2Yr[eIdx];
                if (ce <= 0.0) continue;
                const bool nbFixedWet = nbWet && !isCoupledLake(nb);
                const double bNb = nbFixedWet
                    ? std::max(double(bedElevationM[nb]), hasWaterSurf ? waterSurfaceM[nb] : seaLevelM)
                    : double(bedElevationM[nb]);
                cSum += ce;
                bedRhs += ce * (bNb - bi);
            }
            sc.invDiag[i] = 1.0 / (aOverDt + cSum);
            sc.rhs[i] = aOverDt * sc.hPrev[i] + bedRhs;
            sc.sol[i] = sc.hPrev[i];
        }
    };
    if (workers && grid.cells >= 2048) workers->parallelFor(grid.cells, assemble, 256);
    else assemble(0, grid.cells);

    auto applyOp = [&](const std::vector<double>& x, std::vector<double>& out) {
        auto eval = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const bool wetI = hasWet && oceanWet[i] != 0;
                const bool lakeI = isCoupledLake(i);
                if (wetI && !lakeI) { out[i] = x[i]; continue; }
                const double xi = x[i];
                double val = ((lakeI ? lakeCapM2[i] : grid.area[i]) * invDt) * xi;
                const uint8_t deg = grid.degree[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const size_t eIdx = size_t(grid.cellEdges[i][k]);
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    const bool nbWet = hasWet && oceanWet[nb] != 0;
                    if (lakeI && nbWet) continue;
                    const double ce = (lakeI || nbWet) ? sc.edgeCalvingM2Yr[eIdx] : sc.edgeConductanceM2Yr[eIdx];
                    if (ce <= 0.0) continue;
                    const bool nbFixedWet = nbWet && !isCoupledLake(nb);
                    val += ce * (xi - (nbFixedWet ? 0.0 : x[nb]));
                }
                out[i] = val;
            }
        };
        if (workers && grid.cells >= 2048) workers->parallelFor(grid.cells, eval, 256);
        else eval(0, grid.cells);
    };

    const double rhsNorm2 = detDot(sc.rhs, sc.rhs, sc.partial, workers);
    if (!std::isfinite(rhsNorm2)) return {0, false, std::numeric_limits<double>::infinity()};
    if (rhsNorm2 <= 1.0e-30) return {0, true, 0.0};

    applyOp(sc.sol, sc.ap);
    for (size_t i = 0; i < n; ++i) {
        sc.res[i] = sc.rhs[i] - sc.ap[i];
        sc.z[i] = sc.invDiag[i] * sc.res[i];
        sc.p[i] = sc.z[i];
    }
    double rz = detDot(sc.res, sc.z, sc.partial, workers);
    const double tol2 = 1.0e-20 * rhsNorm2;
    const double acceptTol2 = 1.0e-14 * rhsNorm2;
    const int limit = std::max(0, maxIters);
    int iter = 0;
    for (; iter < limit; ++iter) {
        const double resNorm2 = detDot(sc.res, sc.res, sc.partial, workers);
        if (!std::isfinite(resNorm2)) return {iter, false, std::numeric_limits<double>::infinity()};
        if (resNorm2 <= tol2) return {iter, true, std::sqrt(resNorm2 / rhsNorm2)};
        applyOp(sc.p, sc.ap);
        const double pap = detDot(sc.p, sc.ap, sc.partial, workers);
        if (!(pap > 0.0) || !std::isfinite(pap)) break;
        const double alpha = rz / pap;
        for (size_t i = 0; i < n; ++i) {
            sc.sol[i] += alpha * sc.p[i];
            sc.res[i] -= alpha * sc.ap[i];
            sc.z[i] = sc.invDiag[i] * sc.res[i];
        }
        const double rzNew = detDot(sc.res, sc.z, sc.partial, workers);
        if (!(rzNew > 0.0) || !std::isfinite(rzNew)) { ++iter; break; }
        const double beta = rzNew / rz;
        for (size_t i = 0; i < n; ++i) sc.p[i] = sc.z[i] + beta * sc.p[i];
        rz = rzNew;
    }
    const double finalRes2 = detDot(sc.res, sc.res, sc.partial, workers);
    bool finiteSol = std::isfinite(finalRes2);
    for (size_t i = 0; finiteSol && i < n; ++i) finiteSol = std::isfinite(sc.sol[i]);
    const double relRes = finiteSol ? std::sqrt(finalRes2 / rhsNorm2) : std::numeric_limits<double>::infinity();
    return {iter, finiteSol && finalRes2 <= acceptTol2, relRes};
}

} // namespace derivean::glaciology
