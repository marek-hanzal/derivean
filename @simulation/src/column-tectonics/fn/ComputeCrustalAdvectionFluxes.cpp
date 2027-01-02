// Cohesive Pass-1 MUSCL tectonic edge flux, one-sided edge subduction sink, and Pass-2 lower-crustal Poiseuille flux
// assembly sharing one edge geometry pass for exact pairwise conservation (353 lines).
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

void prepareCrustalAdvectionEdges(const planetColumns::PlanetColumns& columns,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond,
                                  std::span<const double> edgeRiftOpeningFactor,
                                  std::span<const double> edgeConvergenceMetersPerSecond,
                                  std::span<const double> edgeYieldFraction, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::size_t edgeCount = grid.edges.size();
    const bool hasExplicitConvergence = edgeConvergenceMetersPerSecond.size() == edgeCount;
    const bool hasExplicitYield = edgeYieldFraction.size() == edgeCount;
    // Precompute constant-velocity compact edge advection tables ONCE per step (eliminates 19.7 MB grid.edges scans
    // and repeated rift-retention clamps across all CFL substeps).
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
                const bool forward = normalVelocity >= 0.0;
                const std::uint32_t upwind = forward ? first : second;
                const std::uint32_t downwind = forward ? second : first;
                const double sweptArea = std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration;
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
                                                CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* preparedEdgesPointer = workspace.preparedAdvectionEdges.data();
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumFraction = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double outgoingSweptArea = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const auto& prepared = preparedEdgesPointer[incidentEdges[slot]];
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
    for (const double value : workspace.chunkMaximumSubstepOutflowFraction) {
        maximumOutflowFraction = std::max(maximumOutflowFraction, value);
    }
    return maximumOutflowFraction;
}

CrustalAdvectionSubstepFlags computeCrustalAdvectionFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double substepDuration, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue, double elapsedSeconds,
    double precomputedPlanetaryHydrationFraction) {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double planetaryHydrationFraction =
        precomputedPlanetaryHydrationFraction >= 0.0
            ? precomputedPlanetaryHydrationFraction
            : planetColumns::computePlanetaryMeanSurfaceHydrationFraction(columns, workQueue);

    // Fused Cell Pass 1: Green-Gauss MUSCL gradients packed into contiguous scalar and gradient records plus
    // Bird lower-crustal spreading column metrics with inline >1 km felsic pre-filter.
    auto* packedScalarsPointer = workspace.cellAdvectionScalars.data();
    auto* packedGradientsPointer = workspace.cellAdvectionGradients.data();
    auto* cellHasActiveSpreadingPointer = workspace.cellHasActiveSpreading.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            std::uint8_t localHasSurfaceIron = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                CrustalScalarGradients::computeSingleCellFusedPacked(
                    cellIndex, grid, compactGeometry, columns.basaltThicknessMeters, columns.felsicThicknessMeters,
                    columns.cratonicKeelThicknessMeters, edgeRiftOpeningFactor, columns.lithosphereFabric,
                    columns.brittleDamage, packedScalarsPointer[cellIndex], packedGradientsPointer[cellIndex]);
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                if (columns.surfaceIronMassKilograms[columnIndex] > 0.0) {
                    localHasSurfaceIron = 1U;
                }
                if (packedScalarsPointer[columnIndex].felsicThicknessMeters > 1000.0) {
                    const auto spreadingProperties = computeColumnLowerCrustSpreadingProperties(
                        columns, columnIndex, gravity, felsicBuoyancyDensity, felsicPotentialFactor, elapsedSeconds,
                        planetaryHydrationFraction);
                    workspace.cellLowerCrustExcessMeters[columnIndex] = spreadingProperties.lowerCrustExcessMeters;
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                        spreadingProperties.lowerCrustDiffusivitySquareMetersPerSecond;
                    workspace.cellEffectiveExcessOrogenMeters[columnIndex] =
                        spreadingProperties.effectiveExcessOrogenMeters;
                    const bool cellActive = spreadingProperties.totalDiffusivitySquareMetersPerSecond > 0.0;
                    cellHasActiveSpreadingPointer[columnIndex] = cellActive ? 1U : 0U;
                    if (cellActive) {
                        localActiveOrogen = 1U;
                    }
                } else {
                    workspace.cellLowerCrustExcessMeters[columnIndex] = 0.0;
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] = 0.0;
                    workspace.cellEffectiveExcessOrogenMeters[columnIndex] = 0.0;
                    cellHasActiveSpreadingPointer[columnIndex] = 0U;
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

    // Fused Edge Pass 2: One-sided convergent edge subduction sink, division-free TVD face reconstruction with
    // consistent riftRetention for felsic/keel/damage, and guarded lower-crustal spreading.
    const auto* preparedAdvectionPointer = workspace.preparedAdvectionEdges.data();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    auto* rawTransfersPointer = workspace.edgeRawTransfers.data();
    auto* edgeSubductionPointer = workspace.edgeSubductionSinks.data();
    const double* surfaceIronPointer = columns.surfaceIronMassKilograms.data();
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint8_t localHasEdgeSubduction = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& prepared = preparedAdvectionPointer[edgeIndex];
                const EdgeSubductionSinkPacket subductionSink =
                    evaluateEdgeOneSidedSubductionSink(columns, edgeIndex, prepared, substepDuration);
                edgeSubductionPointer[edgeIndex] = subductionSink;
                if (subductionSink.subductingEndSign != 0) {
                    localHasEdgeSubduction = 1U;
                }

                const std::uint32_t upwind = prepared.upwindCellIndex;
                const std::uint32_t downwind = prepared.downwindCellIndex;
                const double effectiveSweptArea = subductionSink.effectiveLateralSweptAreaSquareMeters;
                const std::int8_t effectiveDirectionSign =
                    (effectiveSweptArea > 0.0) ? prepared.directionSign : std::int8_t{0};
                double rawBasalt = 0.0;
                double rawFelsic = 0.0;
                double rawSurfaceIron = 0.0;
                double rawKeel = 0.0;
                double faceFabric = 0.0;
                double faceDamage = 0.0;
                if (effectiveSweptArea > 0.0) {
                    const auto& upwindScalars = packedScalarsPointer[upwind];
                    const auto& downwindScalars = packedScalarsPointer[downwind];
                    const auto& upwindGradients = packedGradientsPointer[upwind];
                    const double riftRetention = prepared.riftRetention;
                    // Exact upwind material-velocity kinematic separation across diverging continent-ocean margins:
                    // face velocity v_normal = 0.5*(v_1 - v_2) exceeds the upwind plate's outward speed v_upwind =
                    // |v_normal| - 0.5*v_div by 0.5*v_div on diverging faces, which otherwise vacuum-sucks continental
                    // felsic crust and cratonic keel into retreating ocean basins. Exact 1.0 under rigid Killing motion
                    // (v_div == 0), convergent margins (v_div == 0), and uniform plate interiors (df == 0).
                    const double edgeDivergence = std::max(0.0, -prepared.convergenceVelocityMetersPerSecond);
                    const double absoluteNormalVelocity = std::abs(prepared.rawNormalVelocityMetersPerSecond);
                    const double kinematicSuctionFraction =
                        (edgeDivergence > 0.0 && absoluteNormalVelocity > 1.0e-15)
                            ? std::clamp((0.5 * edgeDivergence) / absoluteNormalVelocity, 0.0, 1.0)
                            : 0.0;
                    const double continentalMarginContrast =
                        (upwindScalars.felsicThicknessMeters > downwindScalars.felsicThicknessMeters + 1.0)
                            ? math::evaluateSmoothStep(0.0, 4'000.0,
                                                       upwindScalars.felsicThicknessMeters -
                                                           downwindScalars.felsicThicknessMeters)
                            : 0.0;
                    const double continentalKinematicRetention =
                        riftRetention * (1.0 - continentalMarginContrast * kinematicSuctionFraction);
                    const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                        upwindScalars.basaltThicknessMeters, downwindScalars.basaltThicknessMeters,
                        upwindGradients.basaltGradientPerMeter, prepared.scaledUpwindTangent, false);
                    const double faceFelsic =
                        continentalKinematicRetention *
                        CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                            upwindScalars.felsicThicknessMeters,
                            continentalKinematicRetention * downwindScalars.felsicThicknessMeters,
                            upwindGradients.felsicGradientPerMeter, prepared.scaledUpwindTangent, true);
                    const double faceKeel =
                        continentalKinematicRetention *
                        CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                            upwindScalars.cratonicKeelThicknessMeters,
                            continentalKinematicRetention * downwindScalars.cratonicKeelThicknessMeters,
                            upwindGradients.keelGradientPerMeter, prepared.scaledUpwindTangent, true);
                    faceFabric = CrustalScalarGradients::evaluatePrecomputedSignedTvdFaceValue(
                        upwindScalars.lithosphereFabric, downwindScalars.lithosphereFabric,
                        upwindGradients.fabricGradientPerMeter, prepared.scaledUpwindTangent, false);
                    faceDamage = riftRetention *
                                 CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                                     upwindScalars.brittleDamage, riftRetention * downwindScalars.brittleDamage,
                                     upwindGradients.damageGradientPerMeter, prepared.scaledUpwindTangent, false);
                    rawBasalt = effectiveSweptArea * faceBasalt * basaltDensity;
                    rawFelsic = effectiveSweptArea * faceFelsic * felsicDensity;
                    if (hasAnySurfaceIron && surfaceIronPointer[upwind] > 0.0) {
                        const double upwindArea = std::max(cellAreasPointer[upwind], 1.0);
                        rawSurfaceIron = (effectiveSweptArea / upwindArea) * surfaceIronPointer[upwind];
                    }
                    rawKeel = effectiveSweptArea * faceKeel;
                }

                const double rawSignedSpread =
                    (hasAnyActiveOrogen &&
                     ((cellHasActiveSpreadingPointer[upwind] | cellHasActiveSpreadingPointer[downwind]) != 0U))
                        ? evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                              columns, edgeMetricsPointer[edgeIndex], workspace.cellLowerCrustExcessMeters,
                              workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration)
                        : 0.0;

                rawTransfersPointer[edgeIndex] = EdgeRawTransferPacket{
                    .rawBasaltMassKilograms = rawBasalt,
                    .rawFelsicMassKilograms = rawFelsic,
                    .rawSurfaceIronMassKilograms = rawSurfaceIron,
                    .rawKeelVolumeCubicMeters = rawKeel,
                    .rawSignedSpreadMassKilograms = rawSignedSpread,
                    .faceFabric = faceFabric,
                    .faceDamage = faceDamage,
                    .directionSign = effectiveDirectionSign,
                };
            }
            workspace.chunkHasEdgeSubduction[chunkIndex] = localHasEdgeSubduction;
        });

    bool hasAnyEdgeSubduction = false;
    for (const std::uint8_t flag : workspace.chunkHasEdgeSubduction) {
        if (flag != 0U) {
            hasAnyEdgeSubduction = true;
            break;
        }
    }
    return CrustalAdvectionSubstepFlags{
        .hasAnyActiveOrogen = hasAnyActiveOrogen,
        .hasAnySurfaceIron = hasAnySurfaceIron,
        .hasAnyEdgeSubduction = hasAnyEdgeSubduction,
    };
}

} // namespace derivean::simulation::columnTectonics::detail
