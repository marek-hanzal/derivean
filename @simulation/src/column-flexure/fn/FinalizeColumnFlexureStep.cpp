#include "column-flexure/fn/ColumnFlexureStages.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::columnFlexure::detail {
namespace {

[[nodiscard]] ColumnFlexureStepSummary applyZeroMeanOffsetAndBuildSummary(
    planetColumns::PlanetColumns& columns, std::uint32_t cellCount, std::size_t chunkSize, std::size_t chunkCount,
    double meanShiftMeters, double maximumElasticThickness, const FlexureSolveReport& report,
    ColumnFlexureEvolutionWorkspace& workspace, core::WorkQueue* workQueue) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double zeroMeanOffset = workspace.rawFlexuralOffsetMeters[cellIndex] - meanShiftMeters;
                const double previousFlexuralDeflection = columns.flexuralDeflectionMeters[cellIndex];
                columns.flexuralDeflectionMeters[cellIndex] = zeroMeanOffset;
                columns.elevationMeters[cellIndex] += (zeroMeanOffset - previousFlexuralDeflection);
                localMinimum = std::min(localMinimum, zeroMeanOffset);
                localMaximum = std::max(localMaximum, zeroMeanOffset);
            }
            workspace.chunkMinimumDeflection[chunkIndex] = localMinimum;
            workspace.chunkMaximumDeflection[chunkIndex] = localMaximum;
        });

    ColumnFlexureStepSummary summary{};
    summary.solverIterations = report.iterations;
    summary.solverRelativeResidual = report.relativeResidual;
    summary.maximumEffectiveElasticThicknessMeters = maximumElasticThickness;
    summary.minimumFlexuralDeflectionMeters = std::numeric_limits<double>::infinity();
    summary.maximumFlexuralDeflectionMeters = -std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        summary.minimumFlexuralDeflectionMeters =
            std::min(summary.minimumFlexuralDeflectionMeters, workspace.chunkMinimumDeflection[chunkIndex]);
        summary.maximumFlexuralDeflectionMeters =
            std::max(summary.maximumFlexuralDeflectionMeters, workspace.chunkMaximumDeflection[chunkIndex]);
    }
    return summary;
}

} // namespace

void applyElastoplasticFlexuralYielding(const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t cellCount,
                                        std::size_t chunkSize, double foundationStiffnessDensity,
                                        std::uint32_t effectiveMaximumIterations,
                                        ColumnFlexureEvolutionWorkspace& workspace, FlexureSolveReport& report,
                                        core::WorkQueue* workQueue) {
    const auto laplacianGeometry = sphericalMultigrid::acquireCompactScalarLaplacianGeometry(grid);
    const auto* laplacianCells = laplacianGeometry->cells.data();
    constexpr std::uint32_t maximumElastoplasticPicardPasses = 2U;
    for (std::uint32_t yieldPass = 0U; yieldPass < maximumElastoplasticPicardPasses; ++yieldPass) {
        const double* deflectionPointer = workspace.downwardDeflectionMeters.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                std::uint8_t localYielding = 0U;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double elasticThickness = workspace.elasticThicknessMeters[cellIndex];
                    const double baseRigidity = workspace.baseFlexuralRigidityNewtonMeters[cellIndex];
                    if (!(elasticThickness > 1.0) || !(baseRigidity > 0.0)) {
                        continue;
                    }
                    const auto& cell = laplacianCells[cellIndex];
                    const double selfDeflection = deflectionPointer[cellIndex];
                    double discreteLaplacian = cell.geometricDiagonalSum * selfDeflection;
                    for (std::uint8_t slot = 0U; slot < cell.neighborCount; ++slot) {
                        discreteLaplacian -=
                            cell.geometricEdgeFactors[slot] * deflectionPointer[cell.neighborCellIndices[slot]];
                    }
                    const double curvaturePerMeter =
                        std::abs(discreteLaplacian) / std::max(cell.cellAreaSquareMeters, 1.0);
                    const double fiberBendingStressPascals =
                        0.5 * flexureYoungModulusPascals * elasticThickness * curvaturePerMeter;
                    if (fiberBendingStressPascals > lithosphericFlexuralYieldStressPascals) {
                        const double yieldSofteningFactor =
                            std::max(minimumFlexuralDamageRigidityFactor,
                                     lithosphericFlexuralYieldStressPascals / fiberBendingStressPascals);
                        workspace.flexuralRigidityNewtonMeters[cellIndex] = baseRigidity * yieldSofteningFactor;
                        localYielding = 1U;
                    } else {
                        workspace.flexuralRigidityNewtonMeters[cellIndex] = baseRigidity;
                    }
                }
                workspace.chunkHasYieldingFlexure[chunkIndex] = localYielding;
            });

        bool hasAnyYielding = false;
        for (const std::uint8_t flag : workspace.chunkHasYieldingFlexure) {
            if (flag != 0U) {
                hasAnyYielding = true;
                break;
            }
        }
        if (!hasAnyYielding) {
            break;
        }
        const FlexureSolveReport yieldedReport = solveSphericalElasticFlexure(
            grid, workspace.flexuralRigidityNewtonMeters, foundationStiffnessDensity, workspace.rightHandSideNewtons,
            workspace.downwardDeflectionMeters, workspace.solverWorkspace, effectiveMaximumIterations,
            flexureSolverRelativeTolerance, workQueue, true, workspace.membraneStiffnessNewtonsPerCubicMeter,
            workspace.submarineFoundationStiffnessNewtonsPerCubicMeter);
        report.iterations += yieldedReport.iterations;
        report.relativeResidual = yieldedReport.relativeResidual;
        report.converged = yieldedReport.converged;
        if (!yieldedReport.converged) {
            break;
        }
    }
}

ColumnFlexureStepSummary commitZeroMeanFlexuralDeflection(
    planetColumns::PlanetColumns& columns, std::uint32_t cellCount, std::size_t chunkSize, std::size_t chunkCount,
    double maximumElasticThickness, const FlexureSolveReport& report, ColumnFlexureEvolutionWorkspace& workspace,
    core::WorkQueue* workQueue, std::span<const double> priorCommittedFlexuralDeflectionMeters,
    double asthenosphericRelaxationDecay) {
    const auto& grid = *columns.grid;
    const bool blendWithPriorDeflection =
        (asthenosphericRelaxationDecay > 0.0) && (priorCommittedFlexuralDeflectionMeters.size() == cellCount);
    const double* priorDeflectionPointer =
        blendWithPriorDeflection ? priorCommittedFlexuralDeflectionMeters.data() : nullptr;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedOffset{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double rawOffset =
                    workspace.airyDownwardDeflectionMeters[cellIndex] - workspace.downwardDeflectionMeters[cellIndex];
                workspace.rawFlexuralOffsetMeters[cellIndex] = rawOffset;
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localWeightedOffset, solidAngle * rawOffset);
                world::accumulate(localSolidAngle, solidAngle);
            }
            workspace.chunkWeightedOffsetSums[chunkIndex] = world::combined(localWeightedOffset);
            workspace.chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
        });

    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkSolidAngleSums);
    const double meanEquilibriumOffset =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkWeightedOffsetSums) / totalSolidAngle)
            : 0.0;

    double finalMeanShift = meanEquilibriumOffset;
    if (blendWithPriorDeflection) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localWeightedBlended{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double equilibriumOffset =
                        workspace.rawFlexuralOffsetMeters[cellIndex] - meanEquilibriumOffset;
                    const double blendedOffset =
                        equilibriumOffset +
                        (priorDeflectionPointer[cellIndex] - equilibriumOffset) * asthenosphericRelaxationDecay;
                    workspace.rawFlexuralOffsetMeters[cellIndex] = blendedOffset;
                    world::accumulate(localWeightedBlended, grid.cellSolidAnglesSteradians[cellIndex] * blendedOffset);
                }
                workspace.chunkWeightedOffsetSums[chunkIndex] = world::combined(localWeightedBlended);
            });
        finalMeanShift =
            totalSolidAngle > 0.0
                ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkWeightedOffsetSums) / totalSolidAngle)
                : 0.0;
    }

    return applyZeroMeanOffsetAndBuildSummary(columns, cellCount, chunkSize, chunkCount, finalMeanShift,
                                              maximumElasticThickness, report, workspace, workQueue);
}

ColumnFlexureStepSummary evaluateQuasiStaticFlexuralRelaxationStep(
    planetColumns::PlanetColumns& columns, std::span<const double> priorCommittedFlexuralDeflectionMeters,
    double durationSeconds, double midpointElapsedSeconds, double planetaryMeanSurfaceTemperatureKelvin,
    double totalSpatialSurfaceWaterMassKilograms, std::uint32_t cellCount, std::size_t chunkSize,
    std::size_t chunkCount, ColumnFlexureEvolutionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const double* priorDeflectionPointer = priorCommittedFlexuralDeflectionMeters.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumElasticThickness = 0.0;
            world::CompensatedSum localWeightedOffset{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double elasticThickness = computeEffectiveElasticThicknessMeters(
                    columns, columnIndex, planetaryMeanSurfaceTemperatureKelvin, totalSpatialSurfaceWaterMassKilograms,
                    midpointElapsedSeconds);
                localMaximumElasticThickness = std::max(localMaximumElasticThickness, elasticThickness);
                const double carbonateRockMassKilograms =
                    std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) *
                    planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
                const double currentCrustMassPerArea =
                    (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                     columns.surfaceIronMassKilograms[columnIndex] + carbonateRockMassKilograms) /
                    area;
                double relaxedMassPerArea = columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex];
                const double relaxationTimescale = computeFlexuralRelaxationTimescaleSeconds(
                    elasticThickness, columns.surfaceLiquidFraction[columnIndex]);
                if (relaxationTimescale > 1.0) {
                    const double relaxationFraction = -std::expm1(-durationSeconds / relaxationTimescale);
                    relaxedMassPerArea += (currentCrustMassPerArea - relaxedMassPerArea) * relaxationFraction;
                } else {
                    relaxedMassPerArea = currentCrustMassPerArea;
                }
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] = relaxedMassPerArea;

                const double offset = priorDeflectionPointer[columnIndex];
                workspace.rawFlexuralOffsetMeters[columnIndex] = offset;
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                world::accumulate(localWeightedOffset, solidAngle * offset);
                world::accumulate(localSolidAngle, solidAngle);
            }
            workspace.chunkMaximumElasticThickness[chunkIndex] = localMaximumElasticThickness;
            workspace.chunkWeightedOffsetSums[chunkIndex] = world::combined(localWeightedOffset);
            workspace.chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
        });

    double maximumElasticThickness = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        maximumElasticThickness = std::max(maximumElasticThickness, workspace.chunkMaximumElasticThickness[chunkIndex]);
    }
    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkSolidAngleSums);
    const double meanOffset =
        totalSolidAngle > 0.0
            ? (planetColumns::sumDeterministicChunkTotals(workspace.chunkWeightedOffsetSums) / totalSolidAngle)
            : 0.0;
    return applyZeroMeanOffsetAndBuildSummary(columns, cellCount, chunkSize, chunkCount, meanOffset,
                                              maximumElasticThickness, FlexureSolveReport{}, workspace, workQueue);
}

} // namespace derivean::simulation::columnFlexure::detail
