// Cohesive Pass-1 MUSCL tectonic gradients/spreading properties and Pass-2 edge advection, one-sided subduction sink,
// and Bird (1991) lower-crustal Poiseuille flux assembly supporting both full-planet and Osher-Sanders active-set
// local time-stepping (412 lines).
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-tectonics/fn/EvaluateEdgeSubductionSink.hpp"
#include "column-tectonics/fn/MusclCrustalReconstruction.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

inline void computeSingleCellAdvectionProperties(
    const planetColumns::PlanetColumns& columns, const world::voronoiSphere::VoronoiSphereGrid& grid,
    const planetColumns::CompactColumnGridGeometry& compactGeometry, std::span<const double> edgeRiftOpeningFactor,
    double gravity, double felsicBuoyancyDensity, double felsicPotentialFactor, double elapsedSeconds,
    double planetaryHydrationFraction, std::uint32_t columnIndex, CrustalAdvectionWorkspace& workspace,
    std::uint8_t& localActiveOrogen, std::uint8_t& localHasSurfaceIron) noexcept {
    CrustalScalarGradients::computeSingleCellFusedPacked(
        columnIndex, grid, compactGeometry, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
        columns.cratonicKeelThicknessMeters, edgeRiftOpeningFactor, columns.lithosphereFabric, columns.brittleDamage,
        workspace.cellAdvectionScalars[columnIndex], workspace.cellAdvectionGradients[columnIndex]);
    if (columns.surfaceIronMassKilograms[columnIndex] > 0.0) {
        localHasSurfaceIron = 1U;
    }
    if (workspace.cellAdvectionScalars[columnIndex].felsicThicknessMeters > 1000.0) {
        const auto spreadingProperties = computeColumnLowerCrustSpreadingProperties(
            columns, columnIndex, gravity, felsicBuoyancyDensity, felsicPotentialFactor, elapsedSeconds,
            planetaryHydrationFraction);
        workspace.cellLowerCrustExcessMeters[columnIndex] = spreadingProperties.lowerCrustExcessMeters;
        workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
            spreadingProperties.lowerCrustDiffusivitySquareMetersPerSecond;
        workspace.cellEffectiveExcessOrogenMeters[columnIndex] = spreadingProperties.effectiveExcessOrogenMeters;
        const bool cellActive = spreadingProperties.totalDiffusivitySquareMetersPerSecond > 0.0;
        workspace.cellHasActiveSpreading[columnIndex] = cellActive ? 1U : 0U;
        if (cellActive) {
            localActiveOrogen = 1U;
        }
    } else {
        workspace.cellLowerCrustExcessMeters[columnIndex] = 0.0;
        workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] = 0.0;
        workspace.cellEffectiveExcessOrogenMeters[columnIndex] = 0.0;
        workspace.cellHasActiveSpreading[columnIndex] = 0U;
    }
}

[[nodiscard]] inline std::uint8_t computeSingleEdgeAdvectionFlux(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const CrustalAdvectionSubstepFlags& cellFlags, double edgeDurationSeconds, std::size_t edgeIndex,
    CrustalAdvectionWorkspace& workspace) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& prepared = workspace.preparedAdvectionEdges[edgeIndex];
    const EdgeSubductionSinkPacket subductionSink =
        evaluateEdgeOneSidedSubductionSink(columns, edgeIndex, prepared, edgeDurationSeconds);
    workspace.edgeSubductionSinks[edgeIndex] = subductionSink;

    const std::uint32_t upwind = prepared.upwindCellIndex;
    const std::uint32_t downwind = prepared.downwindCellIndex;
    const double effectiveSweptArea = subductionSink.effectiveLateralSweptAreaSquareMeters;
    const std::int8_t effectiveDirectionSign = (effectiveSweptArea > 0.0) ? prepared.directionSign : std::int8_t{0};
    double rawBasalt = 0.0;
    double rawFelsic = 0.0;
    double rawSurfaceIron = 0.0;
    double rawKeel = 0.0;
    double faceFabric = 0.0;
    double faceDamage = 0.0;
    if (effectiveSweptArea > 0.0) {
        const auto& upwindScalars = workspace.cellAdvectionScalars[upwind];
        const auto& downwindScalars = workspace.cellAdvectionScalars[downwind];
        const auto& upwindGradients = workspace.cellAdvectionGradients[upwind];
        const double riftRetention = prepared.riftRetention;
        const double edgeDivergence = std::max(0.0, -prepared.convergenceVelocityMetersPerSecond);
        const double absoluteNormalVelocity = std::abs(prepared.rawNormalVelocityMetersPerSecond);
        const double kinematicSuctionFraction =
            (edgeDivergence > 0.0 && absoluteNormalVelocity > 1.0e-15)
                ? std::clamp((0.5 * edgeDivergence) / absoluteNormalVelocity, 0.0, 1.0)
                : 0.0;
        const double continentalMarginContrast =
            (upwindScalars.felsicThicknessMeters > downwindScalars.felsicThicknessMeters + 1.0)
                ? math::evaluateSmoothStep(0.0, 4'000.0,
                                           upwindScalars.felsicThicknessMeters - downwindScalars.felsicThicknessMeters)
                : 0.0;
        const double continentalKinematicRetention =
            riftRetention * (1.0 - continentalMarginContrast * kinematicSuctionFraction);
        const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
            upwindScalars.basaltThicknessMeters, downwindScalars.basaltThicknessMeters,
            upwindGradients.basaltGradientPerMeter, prepared.scaledUpwindTangent, false);
        const double faceFelsic = continentalKinematicRetention *
                                  CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                      upwindScalars.felsicThicknessMeters,
                                      continentalKinematicRetention * downwindScalars.felsicThicknessMeters,
                                      upwindGradients.felsicGradientPerMeter, prepared.scaledUpwindTangent, true);
        const double faceKeel = continentalKinematicRetention *
                                CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                    upwindScalars.cratonicKeelThicknessMeters,
                                    continentalKinematicRetention * downwindScalars.cratonicKeelThicknessMeters,
                                    upwindGradients.keelGradientPerMeter, prepared.scaledUpwindTangent, true);
        faceFabric = CrustalScalarGradients::evaluatePrecomputedSignedTvdFaceValue(
            upwindScalars.lithosphereFabric, downwindScalars.lithosphereFabric, upwindGradients.fabricGradientPerMeter,
            prepared.scaledUpwindTangent, false);
        faceDamage = riftRetention * CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                         upwindScalars.brittleDamage, riftRetention * downwindScalars.brittleDamage,
                                         upwindGradients.damageGradientPerMeter, prepared.scaledUpwindTangent, false);
        rawBasalt = effectiveSweptArea * faceBasalt * basaltDensity;
        rawFelsic = effectiveSweptArea * faceFelsic * felsicDensity;
        if (cellFlags.hasAnySurfaceIron && columns.surfaceIronMassKilograms[upwind] > 0.0) {
            const double upwindArea = std::max(columns.grid->cellAreasSquareMeters[upwind], 1.0);
            rawSurfaceIron = (effectiveSweptArea / upwindArea) * columns.surfaceIronMassKilograms[upwind];
        }
        rawKeel = effectiveSweptArea * faceKeel;
    }

    const double rawSignedSpread =
        (cellFlags.hasAnyActiveOrogen &&
         ((workspace.cellHasActiveSpreading[upwind] | workspace.cellHasActiveSpreading[downwind]) != 0U))
            ? evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                  columns, compactGeometry.edgeMetrics[edgeIndex], workspace.cellLowerCrustExcessMeters,
                  workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, edgeDurationSeconds)
            : 0.0;

    workspace.edgeRawTransfers[edgeIndex] = EdgeRawTransferPacket{
        .rawBasaltMassKilograms = rawBasalt,
        .rawFelsicMassKilograms = rawFelsic,
        .rawSurfaceIronMassKilograms = rawSurfaceIron,
        .rawKeelVolumeCubicMeters = rawKeel,
        .rawSignedSpreadMassKilograms = rawSignedSpread,
        .faceFabric = faceFabric,
        .faceDamage = faceDamage,
        .directionSign = effectiveDirectionSign,
    };
    return subductionSink.subductingEndSign != 0 ? 1U : 0U;
}

} // namespace

void prepareCrustalAdvectionEdges(const planetColumns::PlanetColumns& columns,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond,
                                  std::span<const double> edgeRiftOpeningFactor,
                                  std::span<const double> edgeConvergenceMetersPerSecond,
                                  std::span<const double> edgeYieldFraction, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue,
                                  const CrustalAdvectionLocalTimeStepSchedule* localTimeStepSchedule) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = grid.edges.size();
    const bool hasExplicitConvergence = edgeConvergenceMetersPerSecond.size() == edgeCount;
    const bool hasExplicitYield = edgeYieldFraction.size() == edgeCount;
    const bool useMixedLocalTimeSteps =
        localTimeStepSchedule != nullptr && localTimeStepSchedule->useActiveSetLocalTimeStepping;
    const std::uint8_t* edgeActivePointer = useMixedLocalTimeSteps ? workspace.edgeIsActiveFlags.data() : nullptr;

    // Precompute constant-velocity compact edge advection tables ONCE per step; under two-level active-set LTS,
    // coarse-interior edges bake in coarseDurationSeconds (stepped once on substep 0) while active edges bake in
    // fineSubstepDurationSeconds (stepped across every substep).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;
                const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                                 ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                                 : 1.0;
                const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
                double convergenceVelocity = 0.0;
                if (hasExplicitConvergence) {
                    convergenceVelocity = edgeConvergenceMetersPerSecond[edgeIndex];
                } else {
                    const core::Vector3Double firstVelocity =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[first],
                                                           columns.plateVelocityEastMetersPerSecond[first]),
                                         core::scaleVector(grid.cellNorthTangents[first],
                                                           columns.plateVelocityNorthMetersPerSecond[first]));
                    const core::Vector3Double secondVelocity =
                        core::addVectors(core::scaleVector(grid.cellEastTangents[second],
                                                           columns.plateVelocityEastMetersPerSecond[second]),
                                         core::scaleVector(grid.cellNorthTangents[second],
                                                           columns.plateVelocityNorthMetersPerSecond[second]));
                    convergenceVelocity = core::computeDotProduct(firstVelocity, edge.outwardTangentFromFirst) +
                                          core::computeDotProduct(secondVelocity, edge.outwardTangentFromSecond);
                }
                const double yieldFraction = hasExplicitYield ? edgeYieldFraction[edgeIndex] : 0.0;

                if (!(std::abs(normalVelocity) > 0.0)) {
                    workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                        .firstCellIndex = first,
                        .secondCellIndex = second,
                        .upwindCellIndex = first,
                        .downwindCellIndex = second,
                        .sweptAreaSquareMeters = 0.0,
                        .edgeLengthMeters = edge.edgeLengthMeters,
                        .rawNormalVelocityMetersPerSecond = 0.0,
                        .convergenceVelocityMetersPerSecond = convergenceVelocity,
                        .yieldFraction = yieldFraction,
                        .riftRetention = riftRetention,
                        .scaledUpwindTangent = core::Vector3Double{},
                        .directionSign = 0,
                    };
                    workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                        .firstCellIndex = first,
                        .secondCellIndex = second,
                        .sweptAreaSquareMeters = 0.0,
                        .downwindLithosphereAreaFactor = 0.0,
                        .riftRetention = riftRetention,
                    };
                    continue;
                }
                const double edgeDuration =
                    useMixedLocalTimeSteps
                        ? ((edgeActivePointer[edgeIndex] != 0U) ? localTimeStepSchedule->fineSubstepDurationSeconds
                                                                : localTimeStepSchedule->coarseDurationSeconds)
                        : substepDuration;
                const bool forward = normalVelocity >= 0.0;
                const std::uint32_t upwind = forward ? first : second;
                const std::uint32_t downwind = forward ? second : first;
                const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * edgeDuration;
                const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                const double lithosphereAdvectionFraction = std::min(0.45, sweptArea / upwindArea);
                const auto& outwardTangent = forward ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                    .firstCellIndex = first,
                    .secondCellIndex = second,
                    .upwindCellIndex = upwind,
                    .downwindCellIndex = downwind,
                    .sweptAreaSquareMeters = sweptArea,
                    .edgeLengthMeters = edge.edgeLengthMeters,
                    .rawNormalVelocityMetersPerSecond = normalVelocity,
                    .convergenceVelocityMetersPerSecond = convergenceVelocity,
                    .yieldFraction = yieldFraction,
                    .riftRetention = riftRetention,
                    .scaledUpwindTangent = core::scaleVector(outwardTangent, edge.centerDistanceMeters),
                    .directionSign = forward ? std::int8_t{1} : std::int8_t{-1},
                };
                workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                    .firstCellIndex = first,
                    .secondCellIndex = second,
                    .sweptAreaSquareMeters = sweptArea,
                    .downwindLithosphereAreaFactor = lithosphereAdvectionFraction * upwindArea,
                    .riftRetention = riftRetention,
                };
            }
        });
}

double computeMaximumSubstepCellOutflowFraction(const planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                                CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue,
                                                bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::size_t itemCount =
        activeSubsetOnly ? workspace.activeAndHaloCellIndices.size() : static_cast<std::size_t>(columns.columnCount());
    if (itemCount == 0U) {
        return 0.0;
    }
    const std::size_t dispatchChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicColumnChunkSize(itemCount) : cellChunkSize;
    const std::size_t dispatchChunkCount = planetColumns::computeDeterministicChunkCount(itemCount, dispatchChunkSize);
    workspace.ensureChunkStorageCapacity(dispatchChunkCount, 0U);

    const auto* preparedEdgesPointer = workspace.preparedAdvectionEdges.data();
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();
    const std::uint32_t* activeCellsPointer = activeSubsetOnly ? workspace.activeAndHaloCellIndices.data() : nullptr;
    const std::uint8_t* activeEdgeFlagsPointer = activeSubsetOnly ? workspace.edgeIsActiveFlags.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        itemCount, dispatchChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumFraction = 0.0;
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const std::uint32_t cellIndex =
                    activeSubsetOnly ? activeCellsPointer[itemPosition] : static_cast<std::uint32_t>(itemPosition);
                double outgoingSweptArea = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = incidentEdges[slot];
                    if (activeEdgeFlagsPointer != nullptr && activeEdgeFlagsPointer[edgeIndex] == 0U) {
                        continue;
                    }
                    const auto& prepared = preparedEdgesPointer[edgeIndex];
                    if (static_cast<int>(incidentSigns[slot]) * static_cast<int>(prepared.directionSign) > 0) {
                        outgoingSweptArea += prepared.sweptAreaSquareMeters;
                    }
                }
                const double outflowFraction = outgoingSweptArea / std::max(cellAreasPointer[cellIndex], 1.0);
                localMaximumFraction = std::max(localMaximumFraction, outflowFraction);
            }
            workspace.chunkMaximumSubstepOutflowFraction[chunkIndex] = localMaximumFraction;
        });

    double maximumOutflowFraction = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < dispatchChunkCount; ++chunkIndex) {
        maximumOutflowFraction =
            std::max(maximumOutflowFraction, workspace.chunkMaximumSubstepOutflowFraction[chunkIndex]);
    }
    return maximumOutflowFraction;
}

CrustalAdvectionSubstepFlags computeCrustalAdvectionCellPropertiesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
    core::WorkQueue* workQueue, double elapsedSeconds, double precomputedPlanetaryHydrationFraction,
    bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::size_t itemCount =
        activeSubsetOnly ? workspace.activeAndHaloCellIndices.size() : static_cast<std::size_t>(columns.columnCount());
    if (itemCount == 0U) {
        return {};
    }
    const double planetaryHydrationFraction =
        precomputedPlanetaryHydrationFraction >= 0.0
            ? precomputedPlanetaryHydrationFraction
            : planetColumns::computePlanetaryMeanSurfaceHydrationFraction(columns, workQueue);
    const std::size_t dispatchChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicColumnChunkSize(itemCount) : cellChunkSize;
    const std::size_t dispatchChunkCount = planetColumns::computeDeterministicChunkCount(itemCount, dispatchChunkSize);
    workspace.ensureChunkStorageCapacity(dispatchChunkCount, 0U);
    const std::uint32_t* activeCellsPointer = activeSubsetOnly ? workspace.activeAndHaloCellIndices.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        itemCount, dispatchChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            std::uint8_t localHasSurfaceIron = 0U;
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const std::uint32_t columnIndex =
                    activeSubsetOnly ? activeCellsPointer[itemPosition] : static_cast<std::uint32_t>(itemPosition);
                computeSingleCellAdvectionProperties(columns, grid, compactGeometry, edgeRiftOpeningFactor, gravity,
                                                     felsicBuoyancyDensity, felsicPotentialFactor, elapsedSeconds,
                                                     planetaryHydrationFraction, columnIndex, workspace,
                                                     localActiveOrogen, localHasSurfaceIron);
            }
            workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
            workspace.chunkHasSurfaceIron[chunkIndex] = localHasSurfaceIron;
        });

    bool hasAnyActiveOrogen = false;
    bool hasAnySurfaceIron = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < dispatchChunkCount; ++chunkIndex) {
        hasAnyActiveOrogen = hasAnyActiveOrogen || (workspace.chunkHasActiveOrogen[chunkIndex] != 0U);
        hasAnySurfaceIron = hasAnySurfaceIron || (workspace.chunkHasSurfaceIron[chunkIndex] != 0U);
    }
    return CrustalAdvectionSubstepFlags{
        .hasAnyActiveOrogen = hasAnyActiveOrogen,
        .hasAnySurfaceIron = hasAnySurfaceIron,
        .hasAnyEdgeSubduction = false,
    };
}

CrustalAdvectionSubstepFlags computeCrustalAdvectionEdgeFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    const CrustalAdvectionSubstepFlags& cellFlags, double substepDuration, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue,
    const CrustalAdvectionLocalTimeStepSchedule* localTimeStepSchedule, bool activeSubsetOnly) {
    const std::size_t itemCount = activeSubsetOnly ? workspace.activeEdgeIndices.size() : columns.edgeCount();
    CrustalAdvectionSubstepFlags result = cellFlags;
    result.hasAnyEdgeSubduction = false;
    if (itemCount == 0U) {
        return result;
    }
    const std::size_t dispatchChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicEdgeChunkSize(itemCount) : edgeChunkSize;
    const std::size_t dispatchChunkCount = planetColumns::computeDeterministicChunkCount(itemCount, dispatchChunkSize);
    workspace.ensureChunkStorageCapacity(0U, dispatchChunkCount);

    const bool useMixedLocalTimeSteps =
        !activeSubsetOnly && localTimeStepSchedule != nullptr && localTimeStepSchedule->useActiveSetLocalTimeStepping;
    const std::uint8_t* edgeActivePointer = useMixedLocalTimeSteps ? workspace.edgeIsActiveFlags.data() : nullptr;
    const std::uint32_t* activeEdgesPointer = activeSubsetOnly ? workspace.activeEdgeIndices.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        itemCount, dispatchChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginItem, std::size_t endItem) noexcept {
            std::uint8_t localHasEdgeSubduction = 0U;
            for (std::size_t itemPosition = beginItem; itemPosition < endItem; ++itemPosition) {
                const std::size_t edgeIndex =
                    activeSubsetOnly ? static_cast<std::size_t>(activeEdgesPointer[itemPosition]) : itemPosition;
                const double edgeDuration =
                    useMixedLocalTimeSteps
                        ? ((edgeActivePointer[edgeIndex] != 0U) ? localTimeStepSchedule->fineSubstepDurationSeconds
                                                                : localTimeStepSchedule->coarseDurationSeconds)
                        : substepDuration;
                localHasEdgeSubduction |= computeSingleEdgeAdvectionFlux(columns, compactGeometry, cellFlags,
                                                                         edgeDuration, edgeIndex, workspace);
            }
            workspace.chunkHasEdgeSubduction[chunkIndex] = localHasEdgeSubduction;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < dispatchChunkCount; ++chunkIndex) {
        if (workspace.chunkHasEdgeSubduction[chunkIndex] != 0U) {
            result.hasAnyEdgeSubduction = true;
            break;
        }
    }
    return result;
}

} // namespace derivean::simulation::columnTectonics::detail
