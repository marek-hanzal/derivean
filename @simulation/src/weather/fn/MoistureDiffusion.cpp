#include "weather/fn/Climate.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::weather {
namespace {

struct DiffusionScratch {
    std::vector<double> rhs, x, r, z, p, ap, invDiag, partial;
};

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
    if (workers && n >= 1024) workers->parallelFor(blocks, eval, 4);
    else eval(0, blocks);
    double sum = 0.0;
    for (int bi = 0; bi < blocks; ++bi) sum += partial[size_t(bi)];
    return sum;
}

} // namespace

// Unconditionally stable Backward-Euler synoptic moisture diffusion:
//   (diag(A) + tau * L_w) P_new = diag(A) * P_old,
// where L_w is the symmetric Voronoi graph Laplacian. Strict SPD M-matrix guarantees
// exact area-weighted mass conservation, non-negativity, maximum principle, zero CFL cap,
// and 1-vs-N worker bit-exactness via fixed-block Jacobi-PCG.
void diffuseMoistureImplicit(const grid::IcoGrid& grid, std::span<float> field,
                             double tauM2, core::Workers* workers) {
    const size_t n = size_t(grid.cells);
    if (field.size() != n || n == 0 || tauM2 <= 0.0) return;

    static thread_local DiffusionScratch tlsWs;
    auto& ws = tlsWs;
    ws.rhs.resize(n);
    ws.x.resize(n);
    ws.r.resize(n);
    ws.z.resize(n);
    ws.p.resize(n);
    ws.ap.resize(n);
    ws.invDiag.resize(n);

    auto init = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double area = std::max(grid.area[i], 1.0);
            double wSum = 0.0;
            for (uint8_t k = 0; k < grid.degree[i]; ++k) wSum += grid.edges[size_t(grid.cellEdges[i][k])].weight;
            const double p0 = std::max(0.0, double(field[i]));
            ws.x[i] = p0;
            ws.rhs[i] = area * p0;
            ws.invDiag[i] = 1.0 / (area + tauM2 * wSum);
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, init, 256);
    else init(0, grid.cells);

    auto applyOp = [&](const std::vector<double>& in, std::vector<double>& out) {
        auto eval = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double xi = in[i];
                double lap = 0.0;
                for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    lap += grid.edges[size_t(grid.cellEdges[i][k])].weight * (xi - in[nb]);
                }
                out[i] = std::max(grid.area[i], 1.0) * xi + tauM2 * lap;
            }
        };
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, eval, 256);
        else eval(0, grid.cells);
    };

    const double rhsNorm2 = detDot(ws.rhs, ws.rhs, ws.partial, workers);
    if (rhsNorm2 <= 1.0e-30) return;

    applyOp(ws.x, ws.ap);
    for (size_t i = 0; i < n; ++i) {
        ws.r[i] = ws.rhs[i] - ws.ap[i];
        ws.z[i] = ws.invDiag[i] * ws.r[i];
        ws.p[i] = ws.z[i];
    }
    double rz = detDot(ws.r, ws.z, ws.partial, workers);
    const double tol2 = 1.0e-18 * rhsNorm2;
    constexpr int MaxIters = 128;
    for (int iter = 0; iter < MaxIters; ++iter) {
        if (detDot(ws.r, ws.r, ws.partial, workers) <= tol2) break;
        applyOp(ws.p, ws.ap);
        const double pap = detDot(ws.p, ws.ap, ws.partial, workers);
        if (pap <= 1.0e-30) break;
        const double alpha = rz / pap;
        for (size_t i = 0; i < n; ++i) {
            ws.x[i] += alpha * ws.p[i];
            ws.r[i] -= alpha * ws.ap[i];
            ws.z[i] = ws.invDiag[i] * ws.r[i];
        }
        const double rzNew = detDot(ws.r, ws.z, ws.partial, workers);
        const double beta = rz > 1.0e-30 ? (rzNew / rz) : 0.0;
        for (size_t i = 0; i < n; ++i) ws.p[i] = ws.z[i] + beta * ws.p[i];
        rz = rzNew;
    }
    for (size_t i = 0; i < n; ++i) field[i] = float(std::max(0.0, ws.x[i]));
}

} // namespace derivean::weather
