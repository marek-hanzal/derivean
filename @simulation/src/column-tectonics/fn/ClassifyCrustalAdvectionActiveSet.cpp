// Cohesive conservative two-level active-set local time-stepping classifier for crustal advection and lower-crustal
// spreading (285 lines; Osher & Sanders 1983; Berger & Oliger 1984; see docs/credits.md): partitions cells into fine,
// 1-ring halo, and coarse-interior zones purely from local CFL rates, active boundary kinematics, and single-step
// positivity budgets.
#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/EvaluateEdgeSubductionSink.hpp"
#include "column-tectonics/fn/MusclCrustalReconstruction.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/DeterministicActiveSetCompaction.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {
namespace {

[[nodiscard]] double computeEdgeConvergenceVelocityForClassification(
    const planetColumns::PlanetColumns& columns, const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::size_t edgeIndex, std::span<const double> edgeConvergenceMetersPerSecond) noexcept {
    if (edgeIndex < edgeConvergenceMetersPerSecond.size()) {
        return edgeConvergenceMetersPerSecond[edgeIndex];
    }
    const auto& edge = grid.edges[edgeIndex];
    const std::uint32_t first = edge.firstCellIndex;
    const std::uint32_t second = edge.secondCellIndex;
    const core::Vector3Double firstVelocity = core::addVectors(
        core::scaleVector(grid.cellEastTangents[first], columns.plateVelocityEastMetersPerSecond[first]),
        core::scaleVector(grid.cellNorthTangents[first], columns.plateVelocityNorthMetersPerSecond[first]));
    const core::Vector3Double secondVelocity = core::addVectors(
        core::scaleVector(grid.cellEastTangents[second], columns.plateVelocityEastMetersPerSecond[second]),
        core::scaleVector(grid.cellNorthTangents[second], columns.plateVelocityNorthMetersPerSecond[second]));
    return core::computeDotProduct(firstVelocity, edge.outwardTangentFromFirst) +
           core::computeDotProduct(secondVelocity, edge.outwardTangentFromSecond);
}

[[nodiscard]] bool evaluateCellRequiresFineSubcycling(const planetColumns::PlanetColumns& columns,
                                                      const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                      const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                      std::span<const double> edgeNormalVelocityMetersPerSecond,
                                                      const CrustalAdvectionSubstepFlags& initialCellFlags,
                                                      double durationSeconds, std::uint32_t cellIndex,
                                                      const CrustalAdvectionWorkspace& workspace) noexcept {
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const auto* packedScalarsPointer = workspace.cellAdvectionScalars.data();
    const auto* packedGradientsPointer = workspace.cellAdvectionGradients.data();
    const auto& selfScalars = packedScalarsPointer[cellIndex];
    const auto& selfGradients = packedGradientsPointer[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
    const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
    const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double keelVolume = selfScalars.cratonicKeelThicknessMeters * cellArea;
    const double mantleMass = columns.mantleMassKilograms[cellIndex];

    double outgoingAreaCoarse = 0.0;
    double incomingAreaCoarse = 0.0;
    double outgoingBasaltCoarse = 0.0;
    double outgoingFelsicCoarse = 0.0;
    double outgoingKeelCoarse = 0.0;
    double incomingCrustCoarse = 0.0;
    double diffusionCourantSum = 0.0;
    double outgoingSpreadCoarse = 0.0;
    double incomingSpreadCoarse = 0.0;

    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = incidentEdges[slot];
        if (workspace.edgeForceActiveFlags[edgeIndex] != 0U) {
            return true;
        }
        const double sign = static_cast<double>(incidentSigns[slot]);
        const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
        const auto& edgeMetrics = edgeMetricsPointer[edgeIndex];
        const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
        const auto& neighborScalars = packedScalarsPointer[neighborIndex];

        if (normalVelocity != 0.0) {
            const double signedOutflowArea = sign * normalVelocity * edgeMetrics.edgeLengthMeters * durationSeconds;
            const double sweptAreaCoarse = std::abs(signedOutflowArea);
            if (signedOutflowArea > 0.0) {
                outgoingAreaCoarse += sweptAreaCoarse;
                const double tangentScale =
                    (2.0 * edgeMetrics.centerDistanceMeters) / std::max(edgeMetrics.edgeLengthMeters, 1.0);
                const core::Vector3Double scaledUpwindTangent =
                    core::scaleVector(compactGeometry.cellGradientHalfLengthTangents[baseSlot + slot], tangentScale);
                const double faceBasalt = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                    selfScalars.basaltThicknessMeters, neighborScalars.basaltThicknessMeters,
                    selfGradients.basaltGradientPerMeter, scaledUpwindTangent, false);
                const double faceFelsic = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                    selfScalars.felsicThicknessMeters, neighborScalars.felsicThicknessMeters,
                    selfGradients.felsicGradientPerMeter, scaledUpwindTangent, true);
                const double faceKeel = CrustalScalarGradients::evaluatePrecomputedTvdFaceValue(
                    selfScalars.cratonicKeelThicknessMeters, neighborScalars.cratonicKeelThicknessMeters,
                    selfGradients.keelGradientPerMeter, scaledUpwindTangent, true);
                outgoingBasaltCoarse += sweptAreaCoarse * faceBasalt * basaltDensity;
                outgoingFelsicCoarse += sweptAreaCoarse * faceFelsic * felsicDensity;
                outgoingKeelCoarse += sweptAreaCoarse * faceKeel;
            } else if (signedOutflowArea < 0.0) {
                incomingAreaCoarse += sweptAreaCoarse;
                const double upperBasalt =
                    std::max(selfScalars.basaltThicknessMeters, neighborScalars.basaltThicknessMeters);
                const double upperFelsic =
                    std::max(selfScalars.felsicThicknessMeters, neighborScalars.felsicThicknessMeters);
                double incomingIron = 0.0;
                if (initialCellFlags.hasAnySurfaceIron && columns.surfaceIronMassKilograms[neighborIndex] > 0.0) {
                    const double neighborArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                    incomingIron = (sweptAreaCoarse / neighborArea) * columns.surfaceIronMassKilograms[neighborIndex];
                }
                incomingCrustCoarse +=
                    sweptAreaCoarse * (upperBasalt * basaltDensity + upperFelsic * felsicDensity) + incomingIron;
            }
        }

        if (initialCellFlags.hasAnyActiveOrogen &&
            ((workspace.cellHasActiveSpreading[cellIndex] | workspace.cellHasActiveSpreading[neighborIndex]) != 0U)) {
            const double rawSpreadMass = evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                columns, edgeMetrics, workspace.cellLowerCrustExcessMeters,
                workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, durationSeconds);
            const double signedSpread = sign * rawSpreadMass;
            if (signedSpread > 0.0) {
                outgoingSpreadCoarse += signedSpread;
                const double felsicDrop = selfScalars.felsicThicknessMeters - neighborScalars.felsicThicknessMeters;
                if (felsicDrop > 1.0) {
                    const double neighborArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                    const double maximumNonInvertingMass =
                        0.45 * felsicDrop * felsicDensity * ((cellArea * neighborArea) / (cellArea + neighborArea));
                    if (signedSpread >= 0.999999 * maximumNonInvertingMass) {
                        return true;
                    }
                    diffusionCourantSum += signedSpread / (felsicDrop * felsicDensity * cellArea);
                }
            } else if (signedSpread < 0.0) {
                incomingSpreadCoarse += -signedSpread;
            }
        }
    }

    if (outgoingAreaCoarse > crustalAdvectionCflNumber * cellArea ||
        incomingAreaCoarse > crustalAdvectionCflNumber * cellArea) {
        return true;
    }
    if ((basaltMass > 0.0 && outgoingBasaltCoarse > 0.45 * basaltMass) ||
        (felsicMass > 0.0 && outgoingFelsicCoarse > 0.45 * felsicMass) ||
        (keelVolume > 0.0 && outgoingKeelCoarse > 0.45 * keelVolume) || incomingCrustCoarse > 0.20 * mantleMass) {
        return true;
    }
    if (diffusionCourantSum > lowerCrustDiffusionCflNumber || incomingSpreadCoarse > 0.15 * mantleMass) {
        return true;
    }
    if (outgoingSpreadCoarse > 0.0) {
        const double excessDonorMass = workspace.cellEffectiveExcessOrogenMeters[cellIndex] * felsicDensity * cellArea;
        const double availableBasalFelsicMass =
            columnStratigraphy::computeAvailableCrystallineFelsicMassPerAreaKilogramsPerSquareMeter(
                columns.stratigraphy, cellIndex) *
            cellArea;
        const double maximumDonorFelsic =
            std::min({0.25 * felsicMass, 0.50 * excessDonorMass, availableBasalFelsicMass});
        if (outgoingSpreadCoarse > maximumDonorFelsic) {
            return true;
        }
    }
    return false;
}

} // namespace

CrustalAdvectionLocalTimeStepSchedule classifyCrustalAdvectionActiveSet(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeNormalVelocityMetersPerSecond, std::span<const double> edgeRiftOpeningFactor,
    std::span<const double> edgeConvergenceMetersPerSecond, std::span<const double> edgeYieldFraction,
    const CrustalAdvectionSubstepFlags& initialCellFlags, double durationSeconds, std::uint32_t substepCount,
    std::size_t cellChunkSize, std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
    core::WorkQueue* workQueue) {
    CrustalAdvectionLocalTimeStepSchedule schedule{
        .useActiveSetLocalTimeStepping = false,
        .coarseDurationSeconds = durationSeconds,
        .fineSubstepDurationSeconds = durationSeconds / static_cast<double>(substepCount),
        .inverseSubstepCount = 1.0 / static_cast<double>(substepCount),
        .activeAndHaloCellCount = columns.columnCount(),
        .activeEdgeCount = static_cast<std::uint32_t>(columns.edgeCount()),
    };
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (substepCount <= 1U || cellCount == 0U || edgeCount == 0U) {
        workspace.lastStepUsedActiveSetLocalTimeStepping = false;
        workspace.lastActiveAndHaloCellCount = cellCount;
        workspace.lastActiveEdgeCount = static_cast<std::uint32_t>(edgeCount);
        return schedule;
    }

    workspace.edgeForceActiveFlags.resize(edgeCount);
    workspace.cellIsFineFlags.resize(cellCount);
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const bool hasExplicitYield = edgeYieldFraction.size() == edgeCount;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const bool hasRiftOpening =
                    edgeIndex < edgeRiftOpeningFactor.size() && edgeRiftOpeningFactor[edgeIndex] > 0.0;
                if (hasRiftOpening) {
                    workspace.edgeForceActiveFlags[edgeIndex] = 1U;
                    continue;
                }
                const auto& edgeMetrics = edgeMetricsPointer[edgeIndex];
                const std::uint32_t first = edgeMetrics.firstCellIndex;
                const std::uint32_t second = edgeMetrics.secondCellIndex;
                const double convergenceVelocity = computeEdgeConvergenceVelocityForClassification(
                    columns, grid, edgeIndex, edgeConvergenceMetersPerSecond);
                bool hasActiveSubduction = false;
                if (convergenceVelocity > 0.0 && (columns.slabPullLoadKilogramsPerSquareMeter[first] > 1.0 ||
                                                  columns.slabPullLoadKilogramsPerSquareMeter[second] > 1.0)) {
                    const double yieldFraction = hasExplicitYield ? edgeYieldFraction[edgeIndex] : 0.0;
                    const double pairEdgeDamage = planetColumns::evaluatePairEdgeDamage(columns.brittleDamage[first],
                                                                                        columns.brittleDamage[second]);
                    const double boundaryGate =
                        math::evaluateSmoothStep(subductionSinkDamageOnsetThreshold, subductionSinkDamageFullThreshold,
                                                 std::max(pairEdgeDamage, yieldFraction));
                    if (boundaryGate > 0.0) {
                        const PreparedAdvectionEdge probeEdge{
                            .firstCellIndex = first,
                            .secondCellIndex = second,
                            .upwindCellIndex = first,
                            .downwindCellIndex = second,
                            .sweptAreaSquareMeters = 0.0,
                            .edgeLengthMeters = edgeMetrics.edgeLengthMeters,
                            .rawNormalVelocityMetersPerSecond = edgeNormalVelocityMetersPerSecond[edgeIndex],
                            .convergenceVelocityMetersPerSecond = convergenceVelocity,
                            .yieldFraction = yieldFraction,
                            .riftRetention = 1.0,
                            .scaledUpwindTangent = core::Vector3Double{},
                            .directionSign = 0,
                        };
                        hasActiveSubduction =
                            evaluateEdgeOneSidedSubductionSink(columns, edgeIndex, probeEdge, durationSeconds)
                                .subductingEndSign != 0;
                    }
                }
                workspace.edgeForceActiveFlags[edgeIndex] = hasActiveSubduction ? 1U : 0U;
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellIsFineFlags[cellIndex] =
                    evaluateCellRequiresFineSubcycling(
                        columns, grid, compactGeometry, edgeNormalVelocityMetersPerSecond, initialCellFlags,
                        durationSeconds, static_cast<std::uint32_t>(cellIndex), workspace)
                        ? 1U
                        : 0U;
            }
        });

    const planetColumns::ActiveSetCompactionSummary compaction = planetColumns::buildActiveEdgesAndHaloIndexSets(
        grid, &compactGeometry, workspace.cellIsFineFlags, cellChunkSize, edgeChunkSize, workspace.edgeIsActiveFlags,
        workspace.cellIsActiveOrHaloFlags, workspace.compactionChunkCounts, workspace.compactionChunkOffsets,
        workspace.activeAndHaloCellIndices, workspace.activeEdgeIndices, workQueue);

    schedule.useActiveSetLocalTimeStepping = compaction.useActiveSet;
    schedule.activeAndHaloCellCount = compaction.activeAndHaloCellCount;
    schedule.activeEdgeCount =
        compaction.useActiveSet ? compaction.activeEdgeCount : static_cast<std::uint32_t>(edgeCount);
    workspace.lastStepUsedActiveSetLocalTimeStepping = schedule.useActiveSetLocalTimeStepping;
    workspace.lastActiveAndHaloCellCount = schedule.activeAndHaloCellCount;
    workspace.lastActiveEdgeCount = schedule.activeEdgeCount;
    return schedule;
}

} // namespace derivean::simulation::columnTectonics::detail
