#include "isostasy/fn/FlexuralSolver.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"

#include <algorithm>
#include <cmath>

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

} // namespace

FlexWorkspace& flexWorkspace() {
    static thread_local FlexWorkspace tlsWs;
    return tlsWs;
}

void solveFlexuralPlate(const grid::IcoGrid& grid, FlexWorkspace& ws,
                        std::vector<double>& solution,
                        std::span<const double> rhsIn,
                        std::span<const double> kNorm,
                        std::span<const double> rigidityNorm,
                        std::span<const uint8_t> brokenEdge,
                        bool anyBroken,
                        core::Workers* workers) {
    const int n = grid.cells;
    if (rigidityNorm.size() != size_t(n) || kNorm.size() != size_t(n) || rhsIn.size() != size_t(n)) return;
    ensureFlexGridCache(grid, ws);
    bool anyFlex = false;
    for (int i = 0; i < n; ++i) anyFlex |= rigidityNorm[size_t(i)] > 0.0;
    if (!anyFlex) {
        for (int i = 0; i < n; ++i) solution[size_t(i)] = rhsIn[size_t(i)] / kNorm[size_t(i)];
        return;
    }

    const bool useBroken = anyBroken && brokenEdge.size() == grid.edges.size();
    const int blockSize = rheology::lidBlockSize(n), blocks = rheology::lidBlockCount(n);
    ws.invDiag.resize(size_t(n)); ws.scratch.resize(size_t(n)); ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n)); ws.precond.resize(size_t(n)); ws.direction.resize(size_t(n));
    ws.partialA.resize(size_t(blocks)); ws.partialB.resize(size_t(blocks)); ws.partial4.resize(size_t(blocks));
    if (useBroken) ws.effRigidity.resize(size_t(n));

    const auto& activeWeights = useBroken ? ws.weights : ws.baseWeights;
    const double* __restrict invAPtr = ws.invArea.data();
    const double* __restrict rigPtr = useBroken ? ws.effRigidity.data() : rigidityNorm.data();
    const double* __restrict kPtr = kNorm.data();
    const double* __restrict rhsPtr = rhsIn.data();
    const double* __restrict areaPtr = grid.area.data();
    const auto* __restrict nbrPtr = ws.nbrs.data();
    const auto* __restrict wPtr = activeWeights.data();
    double* __restrict invDPtr = ws.invDiag.data(), * __restrict solPtr = solution.data();
    double* __restrict scPtr = ws.scratch.data(), * __restrict appPtr = ws.applied.data();
    double* __restrict resPtr = ws.residual.data(), * __restrict precPtr = ws.precond.data();
    double* __restrict dirPtr = ws.direction.data();
    double* __restrict partAPtr = ws.partialA.data(), * __restrict partBPtr = ws.partialB.data();
    auto* __restrict part4Ptr = ws.partial4.data();
    profile::StepProfile* prof = profile::activeProfile();

    // Persistent-team PCG eliminates per-iteration thread-pool wakeups while fixed ascending
    // block reductions keep 1-vs-N thread outputs bit-identical. Cap at 8 threads on L6
    // (10 blocks/thread) and 4 threads on L4 to avoid OS barrier-preemption convoys.
    auto runBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) noexcept {
        const int bBegin = (blocks * tid) / teamSize;
        const int bEnd = (blocks * (tid + 1)) / teamSize;
        const auto forBlocks = [&](auto&& fn) {
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                fn(b, first, std::min(first + blockSize, n));
            }
        };

        if (useBroken) {
            forBlocks([&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const uint8_t deg = grid.degree[size_t(i)];
                    auto& w = ws.weights[size_t(i)];
                    w = ws.baseWeights[size_t(i)];
                    bool edgeBroken = false;
                    for (int k = 0; k < deg; ++k)
                        if (brokenEdge[size_t(grid.cellEdges[size_t(i)][k])]) { w[k] = 0.0; edgeBroken = true; }
                    // Free-edge BC (M = -D ∇²w = 0; Turcotte & Schubert 2014): zero bending rigidity on broken edge cells.
                    ws.effRigidity[size_t(i)] = edgeBroken ? 0.0 : rigidityNorm[size_t(i)];
                }
            });
            barrier.sync(teamSize);
        }

        // Exact diagonal of A = K_norm + L R L and global buoyancy projection moments.
        forBlocks([&](int b, int first, int last) {
            double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsScale = 0.0;
            for (int i = first; i < last; ++i) {
                const uint8_t deg = grid.degree[size_t(i)];
                const auto& nbrs = grid.neighbors[size_t(i)];
                const auto& w = wPtr[i];
                double sumW = 0.0, nbrDiag = 0.0;
                for (int k = 0; k < deg; ++k) {
                    const double wk = w[k];
                    if (wk == 0.0) continue;
                    sumW += wk;
                    const int j = nbrs[k];
                    nbrDiag += rigPtr[j] * (wk * invAPtr[j]) * wk;
                }
                const double selfTerm = sumW * invAPtr[i];
                const double diag = kPtr[i] + rigPtr[i] * selfTerm * selfTerm + nbrDiag * invAPtr[i];
                const double invD = 1.0 / std::max(kPtr[i], diag);
                invDPtr[i] = invD;
                const double a = areaPtr[i], k = kPtr[i], r = rhsPtr[i];
                rhsInt += a * r;
                solInt += a * k * solPtr[i];
                kInt += a * k;
                rhsScale += a * r * r * invD;
            }
            part4Ptr[b] = {rhsInt, solInt, kInt, rhsScale};
        });
        barrier.sync(teamSize);

        // Project warm-started initial guess onto exact global buoyancy balance
        // sum(area * kNorm * w) == sum(area * rhs) before CG begins.
        double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsScale = 0.0;
        for (int b = 0; b < blocks; ++b) {
            rhsInt += part4Ptr[b][0];
            solInt += part4Ptr[b][1];
            kInt += part4Ptr[b][2];
            rhsScale += part4Ptr[b][3];
        }
        if (kInt > 0.0) {
            const double meanShift = (rhsInt - solInt) / kInt;
            if (std::isfinite(meanShift) && std::abs(meanShift) > 0.0) {
                forBlocks([&](int, int first, int last) {
                    for (int i = first; i < last; ++i) solPtr[i] += meanShift;
                });
                barrier.sync(teamSize);
            }
        }

        auto teamApplyAndDot = [&](const double* __restrict inPtr, bool computeDot) -> double {
            forBlocks([&](int, int first, int last) {
                for (int i = first; i < last; ++i) {
                    const auto& nb = nbrPtr[i];
                    const auto& w = wPtr[i];
                    const double ci = inPtr[i];
                    const double sum = w[0] * (inPtr[nb[0]] - ci) + w[1] * (inPtr[nb[1]] - ci)
                                     + w[2] * (inPtr[nb[2]] - ci) + w[3] * (inPtr[nb[3]] - ci)
                                     + w[4] * (inPtr[nb[4]] - ci) + w[5] * (inPtr[nb[5]] - ci);
                    scPtr[i] = rigPtr[i] * (sum * invAPtr[i]);
                }
            });
            barrier.sync(teamSize);
            forBlocks([&](int b, int first, int last) {
                double dotSum = 0.0;
                for (int i = first; i < last; ++i) {
                    const auto& nb = nbrPtr[i];
                    const auto& w = wPtr[i];
                    const double si = scPtr[i];
                    const double sum = w[0] * (scPtr[nb[0]] - si) + w[1] * (scPtr[nb[1]] - si)
                                     + w[2] * (scPtr[nb[2]] - si) + w[3] * (scPtr[nb[3]] - si)
                                     + w[4] * (scPtr[nb[4]] - si) + w[5] * (scPtr[nb[5]] - si);
                    const double val = kPtr[i] * inPtr[i] + (sum * invAPtr[i]);
                    appPtr[i] = val;
                    if (computeDot) dotSum += areaPtr[i] * inPtr[i] * val;
                }
                if (computeDot) partAPtr[b] = dotSum;
            });
            if (!computeDot) return 0.0;
            barrier.sync(teamSize);
            double sum = 0.0;
            for (int b = 0; b < blocks; ++b) sum += partAPtr[b];
            return sum;
        };

        teamApplyAndDot(solPtr, false);
        forBlocks([&](int b, int first, int last) {
            double sum = 0.0;
            for (int i = first; i < last; ++i) {
                const double r = rhsPtr[i] - appPtr[i];
                const double z = r * invDPtr[i];
                resPtr[i] = r;
                precPtr[i] = z;
                dirPtr[i] = z;
                sum += areaPtr[i] * r * z;
            }
            partBPtr[b] = sum;
        });
        barrier.sync(teamSize);
        double error = 0.0;
        for (int b = 0; b < blocks; ++b) error += partBPtr[b];
        // 1e-14 squared relative residual (~1e-7 relative L2 error on metres, matching float elevation
        // and preserving < 0.05 m global buoyancy integral across all cells).
        const double target = rhsScale > 0.0 ? rhsScale * 1.0e-14 : error * 1.0e-12;
        constexpr int MaxIterations = 512;
        for (int iteration = 0; iteration < MaxIterations && error > target && std::isfinite(error); ++iteration) {
            if (tid == 0 && prof) prof->flexCgIters.fetch_add(1, std::memory_order_relaxed);
            const double denom = teamApplyAndDot(dirPtr, true);
            if (!(denom > 0.0) || !std::isfinite(denom)) break;
            const double step = error / denom;
            if (!std::isfinite(step)) break;
            forBlocks([&](int b, int first, int last) {
                double sum = 0.0;
                for (int i = first; i < last; ++i) {
                    solPtr[i] += step * dirPtr[i];
                    const double r = resPtr[i] - step * appPtr[i];
                    const double z = r * invDPtr[i];
                    resPtr[i] = r;
                    precPtr[i] = z;
                    sum += areaPtr[i] * r * z;
                }
                partBPtr[b] = sum;
            });
            barrier.sync(teamSize);
            double next = 0.0;
            for (int b = 0; b < blocks; ++b) next += partBPtr[b];
            if (!std::isfinite(next)) break;
            const double ratio = next / error;
            forBlocks([&](int, int first, int last) {
                for (int i = first; i < last; ++i) dirPtr[i] = precPtr[i] + ratio * dirPtr[i];
            });
            barrier.sync(teamSize);
            error = next;
        }
    };

    if (workers && n >= 2048) workers->runTeam(std::min(n >= 8192 ? 8 : 4, blocks), runBody);
    else { core::Workers::TeamBarrier dummy; runBody(0, 1, dummy); }
}

} // namespace derivean::isostasy
