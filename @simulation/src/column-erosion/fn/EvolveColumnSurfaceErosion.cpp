#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"

#include "column-erosion/fn/EvaluateCoastalWaveAbrasion.hpp"
#include "column-erosion/fn/EvaluateColumnBioturbationCreep.hpp"
#include "column-erosion/fn/EvaluateFluvialStreamPowerTransport.hpp"
#include "column-erosion/fn/EvaluateGlacialAbrasionTransport.hpp"
#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion {
namespace {

void accumulateSurfaceResurfacingFromWorkspace(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               std::size_t cellChunkSize, const ColumnErosionWorkspace& workspace,
                                               core::WorkQueue* workQueue,
                                               ColumnErosionSurfaceResurfacingOutput& surfaceResurfacingOut) {
    const std::uint32_t cellCount = grid.totalCellCount;
    if (surfaceResurfacingOut.cellStepErodedRockDepthMeters.size() != cellCount ||
        surfaceResurfacingOut.cellStepSedimentBurialMeters.size() != cellCount) {
        return;
    }
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double erodedDepthMeters = workspace.deltaErodedRockDepthMeters[index];
                if (std::isfinite(erodedDepthMeters) && erodedDepthMeters > 0.0) {
                    surfaceResurfacingOut.cellStepErodedRockDepthMeters[index] = static_cast<float>(
                        static_cast<double>(surfaceResurfacingOut.cellStepErodedRockDepthMeters[index]) +
                        erodedDepthMeters);
                }
                const double depositedVolumeCubicMeters = workspace.deltaDepositedSedimentVolumeCubicMeters[index];
                if (std::isfinite(depositedVolumeCubicMeters) && depositedVolumeCubicMeters > 0.0) {
                    const double cellAreaSquareMeters = std::max(grid.cellAreasSquareMeters[index], 1.0);
                    const double burialDepthMeters = depositedVolumeCubicMeters / cellAreaSquareMeters;
                    if (std::isfinite(burialDepthMeters) && burialDepthMeters > 0.0) {
                        surfaceResurfacingOut.cellStepSedimentBurialMeters[index] = static_cast<float>(
                            static_cast<double>(surfaceResurfacingOut.cellStepSedimentBurialMeters[index]) +
                            burialDepthMeters);
                    }
                }
            }
        });
}

} // namespace

std::expected<ColumnErosionStepSummary, std::string> evolveColumnSurfaceErosion(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const columnHydrosphere::HydrosphereErosionClimateContext& climateContext, std::stop_token cancellation,
    core::WorkQueue* workQueue, ColumnErosionSurfaceResurfacingOutput* surfaceResurfacingOut,
    const planetColumns::BedrockElevationRefreshHook* bedrockRefreshHook) {
    ColumnErosionStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column surface erosion requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column surface erosion requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column surface erosion cancelled");
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool bioturbationCandidate = columns.parameters.enableBiosphere && columns.edgeCount() > 0U;
    if (!atmosphereActive && !climateContext.valid && !bioturbationCandidate) {
        if (surfaceResurfacingOut != nullptr) {
            surfaceResurfacingOut->cellStepErodedRockDepthMeters.clear();
            surfaceResurfacingOut->cellStepSedimentBurialMeters.clear();
        }
        if (evolveColumnSedimentDiagenesis(columns, durationSeconds, true, workQueue, &climateContext)) {
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }
        planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    if (surfaceResurfacingOut != nullptr) {
        surfaceResurfacingOut->cellStepErodedRockDepthMeters.assign(cellCount, 0.0F);
        surfaceResurfacingOut->cellStepSedimentBurialMeters.assign(cellCount, 0.0F);
    }
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnErosionWorkspace> threadLocalWorkspaceScratch{};
    ColumnErosionWorkspace& workspace = threadLocalWorkspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<ColumnErosionWorkspace> pooledWorkspace(workspace, cellCount, edgeCount);
    workspace.resize(cellCount, edgeCount, cellChunkCount, edgeChunkCount);

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    bool ranFluvialSweep = false;
    if (climateContext.valid) {
        const FluvialTransportStepResult fluvial = evaluateFluvialStreamPowerTransport(
            columns, *compactGeometry, climateContext, durationSeconds, cellChunkSize, workspace, workQueue);
        ranFluvialSweep = fluvial.ranFluvialSweep;
        summary.fluvialTransportedCrustMassKilograms = fluvial.transportedCrustMassKilograms;
        summary.maximumFluvialIncisionDepthMeters = fluvial.maximumIncisionDepthMeters;
        summary.activeFluvialColumnCount = fluvial.activeColumnCount;
        if (fluvial.transportedCrustMassKilograms > 0.0) {
            if (surfaceResurfacingOut != nullptr) {
                accumulateSurfaceResurfacingFromWorkspace(grid, cellChunkSize, workspace, workQueue,
                                                          *surfaceResurfacingOut);
            }
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }

        if (cancellation.stop_requested()) {
            return std::unexpected("Column surface erosion cancelled");
        }

        const GlacialTransportStepResult glacial = evaluateGlacialAbrasionTransport(
            columns, *compactGeometry, climateContext, durationSeconds, cellChunkSize, workspace, workQueue);
        summary.glacialTransportedCrustMassKilograms = glacial.transportedCrustMassKilograms;
        summary.maximumGlacialOverdeepeningMeters = glacial.maximumOverdeepeningMeters;
        summary.activeGlacialColumnCount = glacial.activeColumnCount;
        if (glacial.transportedCrustMassKilograms > 0.0) {
            if (surfaceResurfacingOut != nullptr) {
                accumulateSurfaceResurfacingFromWorkspace(grid, cellChunkSize, workspace, workQueue,
                                                          *surfaceResurfacingOut);
            }
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }
    }

    if (cancellation.stop_requested()) {
        return std::unexpected("Column surface erosion cancelled");
    }

    if (bioturbationCandidate) {
        const BioturbationCreepStepResult bioturbation =
            evaluateColumnBioturbationCreep(columns, *compactGeometry, durationSeconds, cellChunkSize, edgeChunkSize,
                                            workspace, workQueue, &climateContext);
        summary.bioturbationTransportedSoilMassKilograms = bioturbation.transportedSoilMassKilograms;
        summary.activeBioturbationEdgeCount = bioturbation.activeEdgeCount;
        if (bioturbation.transportedSoilMassKilograms > 0.0) {
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }
    }

    if (cancellation.stop_requested()) {
        return std::unexpected("Column surface erosion cancelled");
    }

    if (atmosphereActive && edgeCount > 0U) {
        const double midpointElapsedSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
        const auto& resolvedWindField = climateContext.resolvedSurfaceWindField();
        const columnClimate::TwoDimensionalSurfaceWindField* cachedWindField =
            (climateContext.valid && resolvedWindField.windSpeedTenMetersPerSecond.size() == cellCount)
                ? &resolvedWindField
                : nullptr;
        const CoastalAbrasionStepResult coastal =
            evaluateCoastalWaveAbrasion(columns, *compactGeometry, midpointElapsedSeconds, durationSeconds,
                                        cellChunkSize, edgeChunkSize, workspace, workQueue, cachedWindField);
        summary.coastalTransportedCrustMassKilograms = coastal.transportedCrustMassKilograms;
        summary.maximumCoastalRetreatMeters = coastal.maximumCoastalRetreatMeters;
        summary.activeCoastalEdgeCount = coastal.activeCoastalEdgeCount;
        if (coastal.transportedCrustMassKilograms > 0.0) {
            if (surfaceResurfacingOut != nullptr) {
                accumulateSurfaceResurfacingFromWorkspace(grid, cellChunkSize, workspace, workQueue,
                                                          *surfaceResurfacingOut);
            }
            planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
        }
    }

    if (evolveColumnSedimentDiagenesis(columns, durationSeconds, !ranFluvialSweep, workQueue, &climateContext)) {
        planetColumns::invokeBedrockElevationRefresh(columns, workQueue, bedrockRefreshHook);
    }
    summary.transportedCrustMassKilograms =
        summary.fluvialTransportedCrustMassKilograms + summary.glacialTransportedCrustMassKilograms +
        summary.coastalTransportedCrustMassKilograms + summary.bioturbationTransportedSoilMassKilograms;
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnErosion
