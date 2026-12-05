#include "isostasy/fn/FlexuralSolver.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/FlexuralMultigrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::isostasy {
namespace {

void ensureFlexGridCache(const grid::IcoGrid& grid, FlexWorkspace& ws) {
    const int n = grid.cells;
    if (ws.cachedLevel == grid.level && ws.baseWeights.size() == size_t(n)) return;
    ws.cachedLevel = grid.level;
    ws.nbrs.resize(size_t(n));
    ws.baseWeights.resize(size_t(n));
    ws.weights.resize(size_t(n));
    ws.invArea.resize(size_t(n));
    for (int i = 0; i < n; ++i) {
        ws.invArea[size_t(i)] = 1.0 / grid.area[size_t(i)];
        ws.nbrs[size_t(i)].fill(i);
        ws.baseWeights[size_t(i)].fill(0.0);
        for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
            ws.nbrs[size_t(i)][size_t(k)] = grid.neighbors[size_t(i)][size_t(k)];
            ws.baseWeights[size_t(i)][size_t(k)] = grid.edges[size_t(grid.cellEdges[size_t(i)][size_t(k)])].weight;
        }
    }
}

// Fixed ascending block reduction for strict 1-vs-N bit-exactness.
double detAreaDot(int n, int blockSize, int blocks, const double* area, const double* a, const double* b,
                  double* partial, core::Workers* workers) {
    auto eval = [&](int bi0, int bi1) {
        for (int bi = bi0; bi < bi1; ++bi) {
            const int first = bi * blockSize, last = std::min(first + blockSize, n);
            double acc = 0.0;
            for (int i = first; i < last; ++i) acc += area[i] * a[i] * b[i];
            partial[bi] = acc;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(blocks, eval, 2); else eval(0, blocks);
    double sum = 0.0;
    for (int bi = 0; bi < blocks; ++bi) sum += partial[bi];
    return sum;
}

} // namespace

FlexWorkspace& flexWorkspace() {
    static thread_local FlexWorkspace tlsWs;
    return tlsWs;
}

FlexureSolveStatus solveFlexuralPlate(const grid::IcoGrid& grid, FlexWorkspace& ws,
                                      std::vector<double>& solution,
                                      std::span<const double> rhsIn,
                                      std::span<const double> kNorm,
                                      std::span<const double> rigidityNorm,
                                      std::span<const uint8_t> brokenEdge,
                                      bool anyBroken,
                                      core::Workers* workers) {
    FlexureSolveStatus status{true, 0, 0.0};
    const int n = grid.cells;
    if (rigidityNorm.size() != size_t(n) || kNorm.size() != size_t(n) || rhsIn.size() != size_t(n)) {
        ws.lastStatus = status; return status;
    }
    ensureFlexGridCache(grid, ws);
    bool anyFlex = false;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(rigidityNorm[size_t(i)])) { status = {false, 0, std::numeric_limits<double>::infinity()}; ws.lastStatus = status; return status; }
        anyFlex |= rigidityNorm[size_t(i)] > 0.0;
    }
    if (!anyFlex) {
        bool finiteOk = true;
        for (int i = 0; i < n; ++i) {
            const double v = rhsIn[size_t(i)] / kNorm[size_t(i)];
            solution[size_t(i)] = v; finiteOk &= std::isfinite(v);
        }
        status = {finiteOk, 0, finiteOk ? 0.0 : std::numeric_limits<double>::infinity()};
        ws.lastStatus = status; return status;
    }

    const bool useBroken = anyBroken && brokenEdge.size() == grid.edges.size();
    const int blockSize = rheology::lidBlockSize(n), blocks = rheology::lidBlockCount(n);
    ws.invDiag.resize(size_t(n)); ws.scratch.resize(size_t(n)); ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n)); ws.precond.resize(size_t(n)); ws.direction.resize(size_t(n));
    ws.partialA.resize(size_t(blocks)); ws.partialB.resize(size_t(blocks)); ws.partial4.resize(size_t(blocks));
    if (useBroken) ws.effRigidity.resize(size_t(n));

    if (useBroken) {
        auto prepBroken = [&](int b, int e) {
            for (int i = b; i < e; ++i) {
                auto& w = ws.weights[size_t(i)];
                w = ws.baseWeights[size_t(i)];
                bool eb = false;
                for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                    if (brokenEdge[size_t(grid.cellEdges[size_t(i)][k])]) { w[k] = 0.0; eb = true; }
                ws.effRigidity[size_t(i)] = eb ? 0.0 : rigidityNorm[size_t(i)];
            }
        };
        if (workers && n >= 2048) workers->parallelFor(n, prepBroken, 256); else prepBroken(0, n);
    }

    const auto& activeWeights = useBroken ? ws.weights : ws.baseWeights;
    const double* invA = ws.invArea.data();
    const double* rig = useBroken ? ws.effRigidity.data() : rigidityNorm.data();
    const double* kPtr = kNorm.data();
    const double* rhsPtr = rhsIn.data();
    const double* area = grid.area.data();
    const auto* nbrPtr = ws.nbrs.data();
    const auto* wPtr = activeWeights.data();

    // Diagonal of A = K_norm + L R L and global buoyancy projection moments.
    auto evalDiag = [&](int bi0, int bi1) {
        for (int bi = bi0; bi < bi1; ++bi) {
            const int first = bi * blockSize, last = std::min(first + blockSize, n);
            double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsL2 = 0.0;
            for (int i = first; i < last; ++i) {
                const auto& w = wPtr[i];
                double sumW = 0.0, nbrDiag = 0.0;
                for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                    const double wk = w[k];
                    if (wk == 0.0) continue;
                    sumW += wk;
                    const int j = grid.neighbors[size_t(i)][k];
                    nbrDiag += rig[j] * (wk * invA[j]) * wk;
                }
                const double selfTerm = sumW * invA[i];
                const double diag = kPtr[i] + rig[i] * selfTerm * selfTerm + nbrDiag * invA[i];
                ws.invDiag[size_t(i)] = 1.0 / std::max(kPtr[i], diag);
                const double a = area[i], r = rhsPtr[i];
                rhsInt += a * r; solInt += a * kPtr[i] * solution[size_t(i)];
                kInt += a * kPtr[i]; rhsL2 += a * r * r;
            }
            ws.partial4[size_t(bi)] = {rhsInt, solInt, kInt, rhsL2};
        }
    };
    if (workers && n >= 2048) workers->parallelFor(blocks, evalDiag, 2); else evalDiag(0, blocks);
    double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsL2 = 0.0;
    for (int b = 0; b < blocks; ++b) {
        rhsInt += ws.partial4[size_t(b)][0]; solInt += ws.partial4[size_t(b)][1];
        kInt += ws.partial4[size_t(b)][2]; rhsL2 += ws.partial4[size_t(b)][3];
    }
    if (kInt > 0.0) {
        const double meanShift = (rhsInt - solInt) / kInt;
        if (std::isfinite(meanShift) && std::abs(meanShift) > 0.0)
            for (int i = 0; i < n; ++i) solution[size_t(i)] += meanShift;
    }
    if (!std::isfinite(rhsL2) || !std::isfinite(kInt)) {
        status = {false, 0, std::numeric_limits<double>::infinity()}; ws.lastStatus = status; return status;
    }
    if (!(rhsL2 > 1.0e-30)) {
        bool finiteOk = true;
        for (int i = 0; finiteOk && i < n; ++i) finiteOk &= std::isfinite(solution[size_t(i)]);
        status = {finiteOk, 0, finiteOk ? 0.0 : std::numeric_limits<double>::infinity()}; ws.lastStatus = status; return status;
    }
    auto mg = ensureFlexMultigrid(grid, ws.mg);
    if (mg) prepareFlexMultigridOperators(*mg, kNorm, std::span<const double>(rig, size_t(n)), ws.invDiag, brokenEdge, useBroken, workers);

    auto applyOp = [&](const double* inPtr, double* outPtr) {
        auto p1 = [&](int b, int e) {
            for (int i = b; i < e; ++i) {
                const auto& nb = nbrPtr[i];
                const auto& w = wPtr[i];
                const double ci = inPtr[i];
                const double s = w[0] * (inPtr[nb[0]] - ci) + w[1] * (inPtr[nb[1]] - ci) + w[2] * (inPtr[nb[2]] - ci)
                               + w[3] * (inPtr[nb[3]] - ci) + w[4] * (inPtr[nb[4]] - ci) + w[5] * (inPtr[nb[5]] - ci);
                ws.scratch[size_t(i)] = rig[i] * (s * invA[i]);
            }
        };
        auto p2 = [&](int b, int e) {
            const double* sc = ws.scratch.data();
            for (int i = b; i < e; ++i) {
                const auto& nb = nbrPtr[i];
                const auto& w = wPtr[i];
                const double si = sc[i];
                const double s = w[0] * (sc[nb[0]] - si) + w[1] * (sc[nb[1]] - si) + w[2] * (sc[nb[2]] - si)
                               + w[3] * (sc[nb[3]] - si) + w[4] * (sc[nb[4]] - si) + w[5] * (sc[nb[5]] - si);
                outPtr[i] = kPtr[i] * inPtr[i] + s * invA[i];
            }
        };
        if (workers && n >= 2048) {
            workers->parallelFor(n, p1, 256);
            workers->parallelFor(n, p2, 256);
        } else { p1(0, n); p2(0, n); }
    };

    auto applyPrecond = [&](const std::vector<double>& r, std::vector<double>& z) {
        if (mg) {
            applyFlexVcycle(*mg, r, z, workers);
        } else {
            for (int i = 0; i < n; ++i) z[size_t(i)] = r[size_t(i)] * ws.invDiag[size_t(i)];
        }
    };

    applyOp(solution.data(), ws.applied.data());
    for (int i = 0; i < n; ++i) ws.residual[size_t(i)] = rhsPtr[i] - ws.applied[size_t(i)];
    double resL2 = detAreaDot(n, blockSize, blocks, area, ws.residual.data(), ws.residual.data(), ws.partialA.data(), workers);
    double relRes = std::sqrt(resL2 / rhsL2);
    applyPrecond(ws.residual, ws.precond);
    ws.direction = ws.precond;
    double rz = detAreaDot(n, blockSize, blocks, area, ws.residual.data(), ws.precond.data(), ws.partialB.data(), workers);

    profile::StepProfile* prof = profile::activeProfile();
    constexpr double RelTol = 1.0e-7;
    constexpr int MaxIterations = 256;
    int iter = 0;
    for (; iter < MaxIterations && relRes > RelTol && rz > 0.0 && std::isfinite(rz); ++iter) {
        if (prof) prof->flexCgIters.fetch_add(1, std::memory_order_relaxed);
        applyOp(ws.direction.data(), ws.applied.data());
        const double denom = detAreaDot(n, blockSize, blocks, area, ws.direction.data(), ws.applied.data(), ws.partialA.data(), workers);
        if (!(denom > 0.0) || !std::isfinite(denom)) break;
        const double alpha = rz / denom;
        if (!std::isfinite(alpha)) break;
        auto upd = [&](int b, int e) {
            for (int i = b; i < e; ++i) {
                solution[size_t(i)] += alpha * ws.direction[size_t(i)];
                ws.residual[size_t(i)] -= alpha * ws.applied[size_t(i)];
            }
        };
        if (workers && n >= 2048) workers->parallelFor(n, upd, 256); else upd(0, n);
        resL2 = detAreaDot(n, blockSize, blocks, area, ws.residual.data(), ws.residual.data(), ws.partialA.data(), workers);
        relRes = std::sqrt(resL2 / rhsL2);
        if (relRes <= RelTol) { ++iter; break; }
        applyPrecond(ws.residual, ws.precond);
        const double rzNext = detAreaDot(n, blockSize, blocks, area, ws.residual.data(), ws.precond.data(), ws.partialB.data(), workers);
        if (!std::isfinite(rzNext) || !(rzNext > 0.0)) { ++iter; break; }
        const double beta = rzNext / rz;
        auto updDir = [&](int b, int e) {
            for (int i = b; i < e; ++i) ws.direction[size_t(i)] = ws.precond[size_t(i)] + beta * ws.direction[size_t(i)];
        };
        if (workers && n >= 2048) workers->parallelFor(n, updDir, 256); else updDir(0, n);
        rz = rzNext;
    }
    bool finiteSol = std::isfinite(relRes);
    for (int i = 0; finiteSol && i < n; ++i) finiteSol &= std::isfinite(solution[size_t(i)]);
    status = {finiteSol && relRes <= 1.0e-6, iter, finiteSol ? relRes : std::numeric_limits<double>::infinity()};
    ws.lastStatus = status;
    return status;
}

} // namespace derivean::isostasy
