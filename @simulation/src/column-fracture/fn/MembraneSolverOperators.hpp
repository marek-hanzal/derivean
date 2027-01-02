#pragma once

#include "column-fracture/schema/MembraneSolveReport.hpp"
#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-fracture/schema/TangentVector2D.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <hwy/highway.h>

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFracture::detail {

// Deterministic cell-count-only chunk size preserving exact 1T == NT bitwise parity.
[[nodiscard]] inline constexpr std::size_t computeMembraneSolverChunkSize(std::uint32_t cellCount) noexcept {
    return planetColumns::chooseDeterministicColumnChunkSize(cellCount);
}

template <typename Callback>
inline void dispatchCellChunks(std::uint32_t cellCount, core::WorkQueue* workQueue, Callback&& callback) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, computeMembraneSolverChunkSize(cellCount), workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            callback(chunkIndex, static_cast<std::uint32_t>(beginIndex), static_cast<std::uint32_t>(endIndex));
        });
}

[[nodiscard]] inline double sumChunkReductions(std::span<const double> chunkTotals) noexcept {
    return planetColumns::sumDeterministicChunkTotals(chunkTotals);
}

// Branchless 2-lane Google Highway Knuth (1969) error-free TwoSum accumulation preserving full binary64 compensated
// inner-product accuracy and exact 1T == NT bitwise parity across deterministic cell chunks.
template <class DoublePairTag, class DoublePairVector>
inline void accumulateSimdTwoSumPair(DoublePairTag tag, DoublePairVector amount, DoublePairVector& sumInOut,
                                     DoublePairVector& errorInOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    (void)tag;
    const auto nextSum = highway::Add(sumInOut, amount);
    const auto virtualAmount = highway::Sub(nextSum, sumInOut);
    const auto sumRounding = highway::Sub(sumInOut, highway::Sub(nextSum, virtualAmount));
    const auto amountRounding = highway::Sub(amount, virtualAmount);
    errorInOut = highway::Add(errorInOut, highway::Add(sumRounding, amountRounding));
    sumInOut = nextSum;
}

template <class DoublePairTag, class DoublePairVector>
[[nodiscard]] inline double reduceSimdTwoSumPair(DoublePairTag tag, DoublePairVector sumVector,
                                                 DoublePairVector errorVector) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    alignas(16) double sums[2] = {};
    alignas(16) double errors[2] = {};
    highway::StoreU(sumVector, tag, sums);
    highway::StoreU(errorVector, tag, errors);
    world::CompensatedSum total{};
    world::accumulate(total, sums[0]);
    world::accumulate(total, sums[1]);
    world::accumulate(total, errors[0]);
    world::accumulate(total, errors[1]);
    return world::combined(total);
}

inline void accumulateCoarsePlateTorque(std::int32_t plateIndex, const CompactCoarseTangentFrame& frame,
                                        double residualEast, double residualNorth, double* localTorque) noexcept {
    if (plateIndex < 0) {
        return;
    }
    const std::size_t offset = static_cast<std::size_t>(plateIndex) * 3U;
    localTorque[offset + 0U] +=
        residualEast * static_cast<double>(frame.northX) - residualNorth * static_cast<double>(frame.eastX);
    localTorque[offset + 1U] +=
        residualEast * static_cast<double>(frame.northY) - residualNorth * static_cast<double>(frame.eastY);
    localTorque[offset + 2U] +=
        residualEast * static_cast<double>(frame.northZ) - residualNorth * static_cast<double>(frame.eastZ);
}

void computeBlockJacobiInverseBlocks(std::uint32_t cellCount, MembraneSolverWorkspace& workspace,
                                     core::WorkQueue* workQueue);

void refreshCompactStiffnessAndPreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                              std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                              MembraneSolverWorkspace& workspace, bool computeInverseBlocks,
                                              core::WorkQueue* workQueue);

void packTangentBlockMultigridEntries(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] bool prepareMembranePreconditioner(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const double> cellBasalStiffnessNewtonsPerMeter,
                                                 std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                                 std::span<const double> edgeDamageForCoarsePlates,
                                                 bool enableRigidPlateCoarsePreconditioner, bool rebuildPreconditioner,
                                                 bool rebuildPreconditionerTopology, std::size_t chunkCount,
                                                 MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue,
                                                 std::uint32_t minimumRigidPlateMultigridSubdivisionLevel = 5U);

[[nodiscard]] MembraneSolveReport solveFlexibleMembraneWithRigidPlateMultigrid(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t maximumIterations, double relativeTolerance,
    double rightHandSideNormSquared, MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] double applyCompactTangentOperatorAndDot(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       const MembraneSolverWorkspace& workspace,
                                                       std::span<const TangentVector2D> input,
                                                       std::span<TangentVector2D> output,
                                                       std::vector<double>& chunkSums, core::WorkQueue* workQueue);

void applyInitialCoarseRigidPlateCorrection(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                            std::size_t solverChunkSize, std::size_t chunkCount,
                                            MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

void initializeSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace,
                                                 MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

void updateSearchDirectionFromPreconditioned(std::uint32_t cellCount, bool useCoarseSpace, double searchBeta,
                                             MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

void computeInitialResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                           MembraneSolverWorkspace& workspace, core::WorkQueue* workQueue);

void advanceSolutionResidualAndCoarseTorque(std::uint32_t cellCount, bool hasValidMultigrid, bool useCoarseSpace,
                                            double stepAlpha, MembraneSolverWorkspace& workspace,
                                            core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnFracture::detail
