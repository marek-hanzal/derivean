#include "column-impacts/fn/EvolveColumnImpacts.hpp"

#include "column-impacts/fn/AdvectColumnImpactCatalogInternal.hpp"
#include "column-impacts/fn/EvolveMacroCraterCatalog.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/fn/ValidateColumnImpactCatalog.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::simulation::columnImpacts {

std::expected<void, std::string> advectAndRelaxColumnImpactCatalog(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const ColumnImpactSurfaceResurfacing& surfaceResurfacing, const NewlyCreatedMacroCraters* newlyCreated,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (auto valid = validateCatalogStructureForEvolution(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column impacts catalog evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column impacts evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;
    const double beginSeconds = interval.beginSeconds.toDouble();
    const double endSeconds = (interval.beginSeconds + interval.durationSeconds).toDouble();

    ColumnImpactAdvectionParameters parameters = detail::prepareColumnImpactAdvectionParametersAndSynchronizeBands(
        columns, interval, surfaceResurfacing, workQueue);

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnImpactAdvectionWorkspace> threadLocalWorkspaceScratch{};
    // Bind caller-thread workspace via automatic pointer so WorkQueue worker lambdas never resolve their own empty TLS.
    ColumnImpactAdvectionWorkspace* const workspacePointer = &threadLocalWorkspaceScratch.get();
    ColumnImpactAdvectionWorkspace& workspace = *workspacePointer;
    scratchMemory::ScopedPooledWorkspace<ColumnImpactAdvectionWorkspace> pooledWorkspace(workspace, cellCount);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    parameters.hasAnyPlateMotion =
        detail::prepareColumnImpactAdvectionWorkspace(columns, chunkSize, workspace, workQueue);

    const bool hasAnyPlateMotion = parameters.hasAnyPlateMotion;
    const auto& sourceGenerationIdentifier =
        hasAnyPlateMotion ? workspace.priorGenerationIdentifier : catalog.cellSurfaceGenerationId;
    const auto& sourceFluence =
        hasAnyPlateMotion ? workspace.priorFluence : catalog.cellImpactFluencePerSquareKilometer;
    const auto& sourceBurial = hasAnyPlateMotion ? workspace.priorBurial : catalog.cellImpactBurialDepthMeters;
    const auto& sourceDegradation = hasAnyPlateMotion ? workspace.priorDegradation : catalog.cellImpactDegradation;
    const auto& sourceTracks = hasAnyPlateMotion ? workspace.priorTracks : catalog.cellImpactHistoryTracks;
    const auto& sourceBandFluence =
        hasAnyPlateMotion ? workspace.priorBandFluence : catalog.cellMesoscaleBandFluencePerSquareKilometer;
    const auto& sourceBandTracks =
        hasAnyPlateMotion ? workspace.priorBandTracks : catalog.cellMesoscaleBandHistoryTracks;
    const auto& sourceOriginX = hasAnyPlateMotion ? workspace.priorOriginX : catalog.cellMaterialOriginX;
    const auto& sourceOriginY = hasAnyPlateMotion ? workspace.priorOriginY : catalog.cellMaterialOriginY;
    const auto& sourceOriginZ = hasAnyPlateMotion ? workspace.priorOriginZ : catalog.cellMaterialOriginZ;

    const auto incidentTriangles = detail::acquireCellIncidentTriangles(grid);
    const std::uint32_t* cellIncidentTrianglePointer = incidentTriangles->cellIncidentTriangleIndex.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                std::uint32_t triangleHint = cellIncidentTrianglePointer[cellIndex];
                const double competence = computeColumnSolidCrustCompetence(columns, cellIndex);
                const auto& cellDirection = grid.cellDirections[cellIndex];
                if (!(competence > 0.0)) {
                    detail::resetMoltenCellImpactCatalog(catalog, cellIndex, sourceGenerationIdentifier[cellIndex],
                                                         cellDirection);
                    continue;
                }

                AdvectedCellImpactState cellState{};
                cellState.generationIdentifier = sourceGenerationIdentifier[cellIndex];
                if ((cellState.generationIdentifier & 1U) == 1U) {
                    cellState.generationIdentifier += 1U;
                }
                cellState.fluencePerSquareKilometer = std::max(static_cast<double>(sourceFluence[cellIndex]), 0.0);
                cellState.burialDepthMeters = std::max(static_cast<double>(sourceBurial[cellIndex]), 0.0);
                cellState.degradationOpticalDepth =
                    readPriorDegradationOpticalDepth(sourceTracks[cellIndex], sourceDegradation[cellIndex]);
                cellState.historyTrack = sourceTracks[cellIndex];
                cellState.bandHistoryTracks = sourceBandTracks[cellIndex];
                for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                    cellState.bandFluencePerSquareKilometer[bandIndex] =
                        std::max(static_cast<double>(sourceBandFluence[cellIndex][bandIndex]), 0.0);
                    cellState.bandDegradationOpticalDepth[bandIndex] =
                        cellState.bandHistoryTracks[bandIndex].knotCount > 0U
                            ? readPriorDegradationOpticalDepth(cellState.bandHistoryTracks[bandIndex],
                                                               sourceDegradation[cellIndex])
                            : cellState.degradationOpticalDepth;
                }

                if (hasAnyPlateMotion) {
                    const auto& velocityStart = workspace.cellPlateVelocityVectors[cellIndex];
                    if (velocityStart.coordinateX != 0.0 || velocityStart.coordinateY != 0.0 ||
                        velocityStart.coordinateZ != 0.0) {
                        detail::advectMovingCellImpactStateMidpoint(columns, workspace, parameters, cellIndex,
                                                                    triangleHint, cellState);
                    }
                }

                detail::applyCellSurfaceResurfacingAndRelaxation(
                    columns, parameters, surfaceResurfacing, cellIndex, competence, cellDirection,
                    sourceOriginX[cellIndex], sourceOriginY[cellIndex], sourceOriginZ[cellIndex], cellState);
            }
        });

    if (cancellation.stop_requested()) {
        return std::unexpected("Column impacts evolution cancelled");
    }

    if (auto evolvedCraters = evolveSurvivingSubResolutionMacroCraters(
            columns, beginSeconds, endSeconds, durationSeconds, parameters.planetRadiusMeters,
            parameters.gravityMetersPerSecondSquared, workspace.cellPlateVelocityVectors, hasAnyPlateMotion,
            surfaceResurfacing, newlyCreated, workQueue);
        !evolvedCraters) {
        return std::unexpected(std::move(evolvedCraters.error()));
    }

    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    catalog.elapsedBombardmentSeconds = endSeconds;
    catalog.elapsedBombardmentWholeSeconds = intervalEnd.wholeSeconds;
    catalog.elapsedBombardmentFractionalSeconds = intervalEnd.fractionalNumerator == 0U
                                                      ? 0.0
                                                      : (static_cast<double>(intervalEnd.fractionalNumerator) /
                                                         static_cast<double>(intervalEnd.fractionalDenominator));
    return {};
}

} // namespace derivean::simulation::columnImpacts
