// Reuss stress-consistent nodal strain and shear-rate recovery on the P1 thin-sheet membrane.
#include "rheology/fn/LidMomentumInternal.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::rheology {

void recoverLidMomentumStrainTeam(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                                  std::span<const TriangleStress> triangles,
                                  std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                                  std::vector<PlanarStrain>& triStrain, std::vector<LidStrain>& squared,
                                  std::vector<TangentVector>& squaredNoShear,
                                  std::span<const double> invLengthSquared, bool computeShear,
                                  int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
    const size_t triCount = triangles.size();
    const bool useReuss = invLengthSquared.size() == size_t(grid.cells);
    if (computeShear) {
        forLidBlocksTeam(int(triCount), tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (triangles[size_t(i)].weight == 0.0) {
                    triStrain[size_t(i)] = {};
                    squared[size_t(i)] = {};
                    continue;
                }
                const auto local = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], velocity);
                triStrain[size_t(i)] = local;
                const double shear = 0.5 * (local.xx - local.yy);
                const double div = local.xx + local.yy;
                const double vertical = -div;
                squared[size_t(i)] = {
                    0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                    shear * shear + local.xy * local.xy,
                    div
                };
            }
        });
        barrier.sync(teamSize);
        forLidBlocksTeam(grid.cells, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                double area = 0.0, totalStrain = 0.0, totalShear = 0.0, totalDiv = 0.0;
                const double invNodeLenSq = useReuss ? invLengthSquared[size_t(i)] : 0.0;
                const auto& faces = geometry.cellFaceIdx[size_t(i)];
                const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const int face = faces[side];
                    const TriangleStress ts = triangles[size_t(face)];
                    if (ts.weight <= 0.0) continue;
                    const double weight = halfAreas[side];
                    area += weight;
                    // Reuss stress-consistent nodal strain partitioning (Reuss 1929):
                    // sigma_T = 2 c_T H_T eps_T => eps_k = (c_T H_T / lambda_k^2) eps_T.
                    const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                    const double shareSq = share * share;
                    const LidStrain& sq = squared[size_t(face)];
                    totalStrain += weight * shareSq * sq.strain;
                    totalShear += weight * shareSq * sq.shear;
                    totalDiv += weight * share * sq.divergence;
                }
                strain[size_t(i)] = area > 0.0
                    ? LidStrain{std::sqrt(totalStrain / area), std::sqrt(totalShear / area), totalDiv / area}
                    : LidStrain{};
            }
        });
        barrier.sync(teamSize);
    } else {
        // Inner Picard fast-path: skip unused shear invariant and its nodal sqrt (recovered once at exit).
        forLidBlocksTeam(int(triCount), tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (triangles[size_t(i)].weight == 0.0) {
                    triStrain[size_t(i)] = {};
                    squaredNoShear[size_t(i)] = {};
                    continue;
                }
                const auto local = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], velocity);
                triStrain[size_t(i)] = local;
                const double div = local.xx + local.yy;
                const double vertical = -div;
                squaredNoShear[size_t(i)] = {
                    0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                    div
                };
            }
        });
        barrier.sync(teamSize);
        forLidBlocksTeam(grid.cells, tid, teamSize, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                double area = 0.0, totalStrain = 0.0, totalDiv = 0.0;
                const double invNodeLenSq = useReuss ? invLengthSquared[size_t(i)] : 0.0;
                const auto& faces = geometry.cellFaceIdx[size_t(i)];
                const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const int face = faces[side];
                    const TriangleStress ts = triangles[size_t(face)];
                    if (ts.weight <= 0.0) continue;
                    const double weight = halfAreas[side];
                    area += weight;
                    const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                    const TangentVector sq = squaredNoShear[size_t(face)];
                    totalStrain += weight * (share * share) * sq.x;
                    totalDiv += weight * share * sq.y;
                }
                strain[size_t(i)] = area > 0.0
                    ? LidStrain{std::sqrt(totalStrain / area), 0.0, totalDiv / area}
                    : LidStrain{};
            }
        });
        barrier.sync(teamSize);
    }
}

void recoverLidMomentumStrain(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                              std::span<const TriangleStress> triangles,
                              std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                              std::vector<PlanarStrain>& triStrain, std::vector<LidStrain>& squared,
                              std::vector<TangentVector>& squaredNoShear,
                              core::Workers* workers, std::span<const double> invLengthSquared,
                              bool computeShear) {
    const size_t triCount = triangles.size();
    triStrain.resize(triCount);
    if (computeShear) squared.resize(triCount);
    else squaredNoShear.resize(triCount);
    core::Workers* workPool = grid.cells >= 2048 ? workers : nullptr;
    if (workPool) {
        const int maxP = std::min(8, int(workPool->threads()) + 1);
        workPool->runTeam(maxP, [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) {
            recoverLidMomentumStrainTeam(grid, geometry, triangles, velocity, strain, triStrain,
                                         squared, squaredNoShear, invLengthSquared, computeShear,
                                         tid, teamSize, barrier);
        });
    } else {
        core::Workers::TeamBarrier local;
        recoverLidMomentumStrainTeam(grid, geometry, triangles, velocity, strain, triStrain,
                                     squared, squaredNoShear, invLengthSquared, computeShear,
                                     0, 1, local);
    }
}

void recoverLidShearRates(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                          const LidMomentumForcing& forcing, LidMomentumWorkspace& ws,
                          std::span<const double> lengthSquared, std::span<LidStrain> strain,
                          bool reuseCachedState, core::Workers* workers) {
    const size_t triCount = grid.triangles.size();
    core::Workers* workPool = grid.cells >= 2048 ? workers : nullptr;
    const bool haveCached = reuseCachedState
        && ws.triStrain.size() == triCount
        && ws.triangles.size() == triCount
        && ws.invLengthSquared.size() == size_t(grid.cells);
    if (!haveCached) {
        ws.assembledGrid = nullptr;
        ws.triStrain.resize(triCount);
        ws.triangles.resize(triCount);
        ws.invLengthSquared.resize(size_t(grid.cells));
        forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                ws.invLengthSquared[size_t(i)] = lengthSquared[size_t(i)] > 0.0 ? 1.0 / lengthSquared[size_t(i)] : 0.0;
        });
        forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (!forcing.triActive[size_t(i)]) {
                    ws.triangles[size_t(i)] = {};
                    ws.triStrain[size_t(i)] = {};
                    continue;
                }
                const auto [a, b, c] = geometry.triVerts[size_t(i)];
                const double scaledLen = harmonicTriLengthFromInv(
                    ws.invLengthSquared[size_t(a)], ws.invLengthSquared[size_t(b)], ws.invLengthSquared[size_t(c)])
                    * forcing.triCompliance[size_t(i)];
                ws.triangles[size_t(i)] = {geometry.triTwiceArea[size_t(i)] * scaledLen, scaledLen};
                ws.triStrain[size_t(i)] = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], ws.tangentVelocity);
            }
        });
    }
    ws.triPlastic.resize(triCount);
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (ws.triangles[size_t(i)].weight == 0.0) {
                ws.triPlastic[size_t(i)] = 0.0;
                continue;
            }
            const PlanarStrain& local = ws.triStrain[size_t(i)];
            const double shear = 0.5 * (local.xx - local.yy);
            ws.triPlastic[size_t(i)] = shear * shear + local.xy * local.xy;
        }
    });
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            double area = 0.0, totalShear = 0.0;
            const double invNodeLenSq = ws.invLengthSquared[size_t(i)];
            const auto& faces = geometry.cellFaceIdx[size_t(i)];
            const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
            const uint8_t deg = grid.degree[size_t(i)];
            for (int side = 0; side < deg; ++side) {
                const int face = faces[side];
                const TriangleStress ts = ws.triangles[size_t(face)];
                if (ts.weight <= 0.0) continue;
                const double weight = halfAreas[side];
                area += weight;
                const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                totalShear += weight * (share * share) * ws.triPlastic[size_t(face)];
            }
            strain[size_t(i)].shear = area > 0.0 ? std::sqrt(totalShear / area) : 0.0;
        }
    });
}

} // namespace derivean::rheology
