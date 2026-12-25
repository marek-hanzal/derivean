#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void prepareCrustalAdvectionEdges(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond,
                                  std::span<const double> edgeRiftOpeningFactor, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue) {
    const std::size_t edgeCount = grid.edges.size();
    // Precompute constant-velocity compact edge advection tables ONCE per step (eliminates 19.7 MB grid.edges scans
    // and repeated rift-retention clamps across all CFL substeps).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const double riftRetention = edgeIndex < edgeRiftOpeningFactor.size()
                                                 ? std::clamp(1.0 - edgeRiftOpeningFactor[edgeIndex], 0.0, 1.0)
                                                 : 1.0;
                const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
                if (!(std::abs(normalVelocity) > 0.0)) {
                    workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                        .upwindCellIndex = edge.firstCellIndex,
                        .downwindCellIndex = edge.secondCellIndex,
                        .sweptAreaSquareMeters = 0.0,
                        .riftRetention = riftRetention,
                        .scaledUpwindTangent = core::Vector3Double{},
                    };
                    workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                        .firstCellIndex = edge.firstCellIndex,
                        .secondCellIndex = edge.secondCellIndex,
                        .directionSign = 0.0,
                        .sweptAreaSquareMeters = 0.0,
                        .downwindLithosphereAreaFactor = 0.0,
                        .riftRetention = riftRetention,
                    };
                    continue;
                }
                const bool forward = normalVelocity >= 0.0;
                const std::uint32_t upwind = forward ? edge.firstCellIndex : edge.secondCellIndex;
                const std::uint32_t downwind = forward ? edge.secondCellIndex : edge.firstCellIndex;
                const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration;
                const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                const double lithosphereAdvectionFraction = std::min(0.45, sweptArea / upwindArea);
                const auto& outwardTangent = forward ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                workspace.preparedAdvectionEdges[edgeIndex] = PreparedAdvectionEdge{
                    .upwindCellIndex = upwind,
                    .downwindCellIndex = downwind,
                    .sweptAreaSquareMeters = sweptArea,
                    .riftRetention = riftRetention,
                    .scaledUpwindTangent = core::scaleVector(outwardTangent, edge.centerDistanceMeters),
                };
                workspace.preparedCommitEdges[edgeIndex] = PreparedCommitEdge{
                    .firstCellIndex = edge.firstCellIndex,
                    .secondCellIndex = edge.secondCellIndex,
                    .directionSign = forward ? 1.0 : -1.0,
                    .sweptAreaSquareMeters = sweptArea,
                    .downwindLithosphereAreaFactor = lithosphereAdvectionFraction * upwindArea,
                    .riftRetention = riftRetention,
                };
            }
        });
}

CrustalAdvectionSubstepFlags computeCrustalAdvectionFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double substepDuration, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue) {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    // Fused Cell Pass 1: Green-Gauss MUSCL gradients (via CompactColumnGridGeometry) + Bird lower-crustal spreading
    // column metrics (trapped-basin enclosure weight evaluated lazily on-demand only on active spreading edges).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            std::uint8_t localHasSurfaceIron = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.scalarGradients.computeSingleCellFused(
                    cellIndex, grid, compactGeometry, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
                    columns.cratonicKeelThicknessMeters, edgeRiftOpeningFactor, columns.lithosphereFabric,
                    columns.brittleDamage);
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                if (columns.surfaceIronMassKilograms[columnIndex] > 0.0) {
                    localHasSurfaceIron = 1U;
                }
                const auto spreadingProperties = computeColumnLowerCrustSpreadingProperties(
                    columns, columnIndex, gravity, felsicBuoyancyDensity, felsicPotentialFactor);
                workspace.cellDenudationExcessMeters[columnIndex] = spreadingProperties.denudationExcessMeters;
                workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] =
                    spreadingProperties.denudationDiffusivitySquareMetersPerSecond;
                workspace.cellLowerCrustExcessMeters[columnIndex] = spreadingProperties.lowerCrustExcessMeters;
                workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                    spreadingProperties.lowerCrustDiffusivitySquareMetersPerSecond;
                workspace.cellEffectiveExcessOrogenMeters[columnIndex] =
                    spreadingProperties.effectiveExcessOrogenMeters;
                if (spreadingProperties.totalDiffusivitySquareMetersPerSecond > 0.0) {
                    localActiveOrogen = 1U;
                }
            }
            workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
            workspace.chunkHasSurfaceIron[chunkIndex] = localHasSurfaceIron;
        });

    bool hasAnyActiveOrogen = false;
    for (const std::uint8_t flag : workspace.chunkHasActiveOrogen) {
        if (flag != 0U) {
            hasAnyActiveOrogen = true;
            break;
        }
    }
    bool hasAnySurfaceIron = false;
    for (const std::uint8_t flag : workspace.chunkHasSurfaceIron) {
        if (flag != 0U) {
            hasAnySurfaceIron = true;
            break;
        }
    }

    // Fused Edge Pass 2: Division-free TVD face reconstruction + optional lower-crustal raw spreading.
    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    const double* basaltThicknessPointer = columns.basaltThicknessMeters.data();
    const double* felsicThicknessPointer = columns.felsicThicknessMeters.data();
    const double* keelThicknessPointer = columns.cratonicKeelThicknessMeters.data();
    const double* fabricPointer = columns.lithosphereFabric.data();
    const double* damagePointer = columns.brittleDamage.data();
    const auto* basaltGradientPointer = workspace.scalarGradients.basaltGradientPerMeter.data();
    const auto* felsicGradientPointer = workspace.scalarGradients.felsicGradientPerMeter.data();
    const auto* keelGradientPointer = workspace.scalarGradients.keelGradientPerMeter.data();
    const auto* fabricGradientPointer = workspace.scalarGradients.fabricGradientPerMeter.data();
    const auto* damageGradientPointer = workspace.scalarGradients.damageGradientPerMeter.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& prepared = preparedAdvectionPointer[edgeIndex];
                double rawBasalt = 0.0;
                double rawFelsic = 0.0;
                double rawSurfaceIron = 0.0;
                double rawKeel = 0.0;
                double faceFabric = 0.0;
                double faceDamage = 0.0;
                if (prepared.sweptAreaSquareMeters > 0.0) {
                    const std::uint32_t upwind = prepared.upwindCellIndex;
                    const std::uint32_t downwind = prepared.downwindCellIndex;
                    const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        basaltThicknessPointer[upwind], basaltThicknessPointer[downwind], basaltGradientPointer[upwind],
                        prepared.scaledUpwindTangent, false);
                    const double faceFelsic = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        felsicThicknessPointer[upwind], felsicThicknessPointer[downwind], felsicGradientPointer[upwind],
                        prepared.scaledUpwindTangent, true);
                    const double faceKeel = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        keelThicknessPointer[upwind], keelThicknessPointer[downwind], keelGradientPointer[upwind],
                        prepared.scaledUpwindTangent, true);
                    faceFabric = CrustalScalarGradients::evaluatePrecomputedSignedTvdFaceValue(
                        fabricPointer[upwind], fabricPointer[downwind], fabricGradientPointer[upwind],
                        prepared.scaledUpwindTangent, false);
                    // Fresh asthenosphere upwelling across actively opening rifts/mid-ocean ridges accretes intact
                    // (D = 0) seafloor onto separating flanks instead of spraying ridge-axis damage across oceans.
                    faceDamage = prepared.riftRetention * CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                                              damagePointer[upwind], damagePointer[downwind],
                                                              damageGradientPointer[upwind],
                                                              prepared.scaledUpwindTangent, false);
                    rawBasalt = prepared.sweptAreaSquareMeters * faceBasalt * basaltDensity;
                    rawFelsic = prepared.sweptAreaSquareMeters * faceFelsic * felsicDensity;
                    if (hasAnySurfaceIron && columns.surfaceIronMassKilograms[upwind] > 0.0) {
                        const double upwindArea = std::max(grid.cellAreasSquareMeters[upwind], 1.0);
                        rawSurfaceIron =
                            (prepared.sweptAreaSquareMeters / upwindArea) * columns.surfaceIronMassKilograms[upwind];
                    }
                    rawKeel = prepared.sweptAreaSquareMeters * faceKeel;
                }

                const double rawSignedSpread =
                    hasAnyActiveOrogen
                        ? evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                              columns, edgeMetricsPointer[edgeIndex], workspace.cellDenudationExcessMeters,
                              workspace.cellDenudationDiffusivitySquareMetersPerSecond,
                              workspace.cellLowerCrustExcessMeters,
                              workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration, {},
                              &compactGeometry)
                        : 0.0;

                rawTransfersPointer[edgeIndex] = EdgeRawTransferPacket{
                    .rawBasaltMassKilograms = rawBasalt,
                    .rawFelsicMassKilograms = rawFelsic,
                    .rawSurfaceIronMassKilograms = rawSurfaceIron,
                    .rawKeelVolumeCubicMeters = rawKeel,
                    .rawSignedSpreadMassKilograms = rawSignedSpread,
                    .faceFabric = faceFabric,
                    .faceDamage = faceDamage,
                };
            }
        });
    return CrustalAdvectionSubstepFlags{
        .hasAnyActiveOrogen = hasAnyActiveOrogen,
        .hasAnySurfaceIron = hasAnySurfaceIron,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
