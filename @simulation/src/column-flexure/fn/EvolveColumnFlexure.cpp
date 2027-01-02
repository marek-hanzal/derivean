#include "column-flexure/fn/EvolveColumnFlexure.hpp"

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/ColumnFlexureStages.hpp"
#include "column-flexure/fn/PrepareColumnFlexureLoads.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "column-flexure/schema/ColumnFlexureEvolutionWorkspace.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>

namespace derivean::simulation::columnFlexure {

std::expected<ColumnFlexureStepSummary, std::string> evolveColumnFlexure(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, std::span<const double> priorCommittedFlexuralDeflectionMeters,
    std::uint32_t maximumSolverIterationsOverride) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column flexure evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || durationSeconds < 0.0) {
        return std::unexpected("Column flexure evolution requires a non-negative step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column flexure evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnFlexureEvolutionWorkspace> workspaceScratch{};
    ColumnFlexureEvolutionWorkspace& workspace = workspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<ColumnFlexureEvolutionWorkspace> pooledWorkspace(workspace, cellCount);
    workspace.resize(cellCount, chunkCount);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 1.0e-6);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double foundationStiffnessDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity;

    const bool hasPriorCommittedFlexure =
        (priorCommittedFlexuralDeflectionMeters.size() == cellCount) && (durationSeconds > 0.0);
    const double quasiStaticFlexureHorizonSeconds =
        quasiStaticFlexuralPreservationRatio * asthenosphericFlexuralRelaxationTimescaleSeconds;
    const bool preserveQuasiStaticFlexure =
        hasPriorCommittedFlexure && (durationSeconds <= quasiStaticFlexureHorizonSeconds);

    const double planetaryMeanSurfaceTemperatureKelvin =
        columns.parameters.enableAtmosphere
            ? planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.surfaceTemperatureKelvin,
                                                           columns.surfaceTemperatureKelvin[0U], workQueue)
            : -1.0;
    const double totalSpatialSurfaceWaterMassKilograms =
        columns.parameters.enableAtmosphere ? columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, workQueue)
                                            : 0.0;

    const double midpointElapsedSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    if (preserveQuasiStaticFlexure) {
        return detail::evaluateQuasiStaticFlexuralRelaxationStep(
            columns, priorCommittedFlexuralDeflectionMeters, durationSeconds, midpointElapsedSeconds,
            planetaryMeanSurfaceTemperatureKelvin, totalSpatialSurfaceWaterMassKilograms, cellCount, chunkSize,
            chunkCount, workspace, workQueue);
    }

    const detail::PreparedFlexureLoadSummary preparedLoads = detail::prepareColumnFlexureLoadsAndWarmStart(
        columns, *compactGeometry, durationSeconds, midpointElapsedSeconds, planetaryMeanSurfaceTemperatureKelvin,
        totalSpatialSurfaceWaterMassKilograms, gravity, planetRadiusMeters, foundationStiffnessDensity, cellCount,
        chunkSize, chunkCount, workspace, workQueue);
    if (cancellation.stop_requested()) {
        return std::unexpected("Column flexure evolution cancelled");
    }

    // Solve variational SPD spherical biharmonic flexure seeded from authoritative committed flexural deflection
    // (with deterministic Airy residual fallback in solveSphericalElasticFlexure), followed by up to two
    // elastoplastic yield-curvature Picard passes (Goetze & Evans 1979; McNutt 1984; Burov & Diament 1995).
    const std::uint32_t defaultMaximumIterations =
        std::max(maximumFlexureSolverIterations,
                 static_cast<std::uint32_t>(std::ceil(1.25 * std::sqrt(static_cast<double>(cellCount)))));
    const std::uint32_t effectiveMaximumIterations =
        maximumSolverIterationsOverride > 0U ? maximumSolverIterationsOverride : defaultMaximumIterations;
    FlexureSolveReport report = solveSphericalElasticFlexure(
        grid, workspace.flexuralRigidityNewtonMeters, foundationStiffnessDensity, workspace.rightHandSideNewtons,
        workspace.downwardDeflectionMeters, workspace.solverWorkspace, effectiveMaximumIterations,
        flexureSolverRelativeTolerance, workQueue, preparedLoads.hasCommittedFlexureWarmStart,
        workspace.membraneStiffnessNewtonsPerCubicMeter, workspace.submarineFoundationStiffnessNewtonsPerCubicMeter);

    if (report.converged && preparedLoads.maximumElasticThicknessMeters > 1.0) {
        detail::applyElastoplasticFlexuralYielding(grid, cellCount, chunkSize, foundationStiffnessDensity,
                                                   effectiveMaximumIterations, workspace, report, workQueue);
    }

    // Reject cleanly without mutating columns if PCG failed to converge or produced any non-finite deflection.
    bool allDeflectionsFinite = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!std::isfinite(workspace.downwardDeflectionMeters[cellIndex])) {
            allDeflectionsFinite = false;
            break;
        }
    }
    if (!report.converged || !std::isfinite(report.relativeResidual) || !allDeflectionsFinite) {
        return std::unexpected(std::format(
            "Column flexure PCG solver failed to converge (iterations={}, relativeResidual={:.3e}, tolerance={:.3e})",
            report.iterations, report.relativeResidual, flexureSolverRelativeTolerance));
    }

    if (durationSeconds > 0.0) {
        std::copy(workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter.begin(),
                  workspace.nextRelaxedCrustalMassPerAreaKilogramsPerSquareMeter.end(),
                  columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.begin());
    }

    const double asthenosphericRelaxationDecay =
        hasPriorCommittedFlexure ? std::exp(-durationSeconds / asthenosphericFlexuralRelaxationTimescaleSeconds) : 0.0;
    return detail::commitZeroMeanFlexuralDeflection(
        columns, cellCount, chunkSize, chunkCount, preparedLoads.maximumElasticThicknessMeters, report, workspace,
        workQueue, priorCommittedFlexuralDeflectionMeters,
        asthenosphericRelaxationDecay > 1.0e-12 ? asthenosphericRelaxationDecay : 0.0);
}

} // namespace derivean::simulation::columnFlexure
