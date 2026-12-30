#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

ArchivedSurfaceFlowTileState archiveLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch,
                                                          std::uint64_t lastAccessSequence,
                                                          const PersistentSurfaceFlowStore* store) {
    const std::size_t cellCount = patch.state.cells.size();
    ArchivedSurfaceFlowTileState archived{};
    archived.tileKey = patch.tileKey;
    archived.gridSideCells = patch.gridSideCells;
    archived.localElapsedSeconds = patch.localElapsedSeconds;
    archived.completedCanonicalSubsteps = patch.completedCanonicalSubsteps;
    archived.lastSimulationClock = patch.lastSimulationClock;
    archived.enableAstronomicalForcing = patch.enableAstronomicalForcing;
    archived.enableOpenBoundaryOceanWaves = patch.enableOpenBoundaryOceanWaves;
    archived.initializedWithAmbientOceanWaves = patch.initializedWithAmbientOceanWaves;
    archived.fluidKind = patch.fluidKind;
    archived.impermeableBorderMask = patch.impermeableBorderMask;
    archived.lastAccessSequence = lastAccessSequence;
    archived.oceanWaveForcing = patch.oceanWaveForcing;
    archived.initialBorderAmbientWaveState = patch.initialBorderAmbientWaveState;
    archived.cumulativeLedger = patch.cumulativeLedger;

    archived.cellBedElevationsMeters.resize(cellCount);
    archived.cellMobileDepthsMeters.resize(cellCount);
    archived.cellAccretedBedThicknessesMeters.resize(cellCount);
    archived.cellTemperaturesKelvin.resize(cellCount);
    archived.cellSkinTemperaturesKelvin.resize(cellCount);
    archived.cellDensitiesKilogramsPerCubicMeter.resize(cellCount);
    archived.cellLiquidMassFractions.resize(cellCount);
    archived.cellIronFractions = patch.cellIronFractions;
    archived.cellBaseMatteAlbedosRgb = patch.cellBaseMatteAlbedosRgb;
    archived.cellInitialSkinTemperaturesKelvin = patch.cellInitialSkinTemperaturesKelvin;
    archived.cellInitialBulkTemperaturesKelvin = patch.cellInitialBulkTemperaturesKelvin;
    archived.cellSubmergedAbyssalDepthsMeters = patch.cellSubmergedAbyssalDepthsMeters;
    archived.cellBreakingFoamFraction = patch.cellBreakingFoamFraction;
    archived.edgeUnitDischargesSquareMetersPerSecond = patch.state.edgeUnitDischargesSquareMetersPerSecond;

    const bool hasSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == cellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        archived.cellBedElevationsMeters[cellIndex] = cell.bedElevationMeters;
        archived.cellMobileDepthsMeters[cellIndex] = cell.mobileDepthMeters;
        archived.cellAccretedBedThicknessesMeters[cellIndex] = cell.accretedBedThicknessMeters;
        archived.cellTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
        archived.cellSkinTemperaturesKelvin[cellIndex] =
            hasSkinTemperatures ? patch.cellSkinTemperaturesKelvin[cellIndex] : cell.temperatureKelvin;
        archived.cellDensitiesKilogramsPerCubicMeter[cellIndex] = cell.densityKilogramsPerCubicMeter;
        archived.cellLiquidMassFractions[cellIndex] = cell.liquidMassFraction;
    }
    if (store != nullptr) {
        for (const auto& [applicationKey, appliedSubstep] : store->seamLastPhysicallyAppliedSubsteps) {
            if (applicationKey.sourceRunIdentity == store->sourceRunIdentity &&
                applicationKey.sourceMatterRevision == store->sourceMatterRevision &&
                applicationKey.receiverTileKey == patch.tileKey && appliedSubstep > 0U) {
                archived.seamLastPhysicallyAppliedSubsteps[applicationKey.seamKey] =
                    std::min(appliedSubstep, patch.completedCanonicalSubsteps);
            }
        }
    }
    return archived;
}

bool restoreArchivedSurfaceFlowTile(LocalSurfaceFlowPatch& patch, const ArchivedSurfaceFlowTileState& archivedState,
                                    const planetRun::Snapshot& planetSnapshot, core::WorkQueue* workQueue,
                                    bool populateBaseOverlay,
                                    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler,
                                    std::stop_token cancellation) {
    if (cancellation.stop_requested() || !planetSnapshot.sample || !planetSnapshot.columns()) {
        return false;
    }
    const double radiusMeters = planetSnapshot.reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(archivedState.tileKey, radiusMeters);

    patch = {};
    patch.tileKey = archivedState.tileKey;
    patch.enableAstronomicalForcing = archivedState.enableAstronomicalForcing;
    patch.enableOpenBoundaryOceanWaves = archivedState.enableOpenBoundaryOceanWaves;
    initializeLocalSurfaceFlowPatch(patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false,
                                    populateBaseOverlay, sharedElevationSampler, workQueue, false, true, cancellation);
    if (cancellation.stop_requested()) {
        return false;
    }

    const std::size_t expectedCells = patch.state.cells.size();
    const std::size_t expectedEdges = patch.state.edgeUnitDischargesSquareMetersPerSecond.size();
    if (!patch.sharedGraph || patch.gridSideCells != archivedState.gridSideCells ||
        archivedState.cellBedElevationsMeters.size() != expectedCells ||
        archivedState.cellMobileDepthsMeters.size() != expectedCells ||
        archivedState.cellAccretedBedThicknessesMeters.size() != expectedCells ||
        archivedState.cellTemperaturesKelvin.size() != expectedCells ||
        archivedState.cellSkinTemperaturesKelvin.size() != expectedCells ||
        archivedState.cellDensitiesKilogramsPerCubicMeter.size() != expectedCells ||
        archivedState.cellLiquidMassFractions.size() != expectedCells ||
        archivedState.edgeUnitDischargesSquareMetersPerSecond.size() != expectedEdges) {
        return false;
    }

    patch.fluidKind = archivedState.fluidKind;
    const bool isWaterFluid = patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
    patch.solverConfiguration.freeSurfaceImplicitnessTheta = isWaterFluid ? 0.51 : 1.0;
    patch.solverConfiguration.enableThermalEvolution = !isWaterFluid;
    patch.solverConfiguration.enablePhaseExchange = !isWaterFluid;
    patch.solverConfiguration.coolDryBedSurface = !isWaterFluid;
    patch.initializedWithAmbientOceanWaves = archivedState.initializedWithAmbientOceanWaves;
    patch.impermeableBorderMask = archivedState.impermeableBorderMask;
    patch.oceanWaveForcing = archivedState.oceanWaveForcing;
    if (tileBorderAmbientWaveStateValid(archivedState.initialBorderAmbientWaveState, patch.gridSideCells)) {
        patch.initialBorderAmbientWaveState = archivedState.initialBorderAmbientWaveState;
    } else {
        patch.initialBorderAmbientWaveState = {};
    }
    if (archivedState.cellBaseMatteAlbedosRgb.size() == expectedCells) {
        patch.cellBaseMatteAlbedosRgb = archivedState.cellBaseMatteAlbedosRgb;
    }
    if (archivedState.cellInitialSkinTemperaturesKelvin.size() == expectedCells) {
        patch.cellInitialSkinTemperaturesKelvin = archivedState.cellInitialSkinTemperaturesKelvin;
    }
    if (archivedState.cellInitialBulkTemperaturesKelvin.size() == expectedCells) {
        patch.cellInitialBulkTemperaturesKelvin = archivedState.cellInitialBulkTemperaturesKelvin;
    }
    if (archivedState.cellSubmergedAbyssalDepthsMeters.size() == expectedCells) {
        patch.cellSubmergedAbyssalDepthsMeters = archivedState.cellSubmergedAbyssalDepthsMeters;
    }
    if (archivedState.cellBreakingFoamFraction.size() == expectedCells) {
        patch.cellBreakingFoamFraction = archivedState.cellBreakingFoamFraction;
    } else if (patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
        patch.cellBreakingFoamFraction.assign(expectedCells, 0.0f);
    } else {
        patch.cellBreakingFoamFraction.clear();
    }
    patch.cellSkinTemperaturesKelvin.resize(expectedCells);
    std::uint32_t restoredWetCells = 0U;
    double restoredMaximumLiquidFraction = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < expectedCells; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
        cell.bedElevationMeters = archivedState.cellBedElevationsMeters[cellIndex];
        cell.mobileDepthMeters = archivedState.cellMobileDepthsMeters[cellIndex];
        cell.accretedBedThicknessMeters = archivedState.cellAccretedBedThicknessesMeters[cellIndex];
        cell.temperatureKelvin = archivedState.cellTemperaturesKelvin[cellIndex];
        patch.cellSkinTemperaturesKelvin[cellIndex] = archivedState.cellSkinTemperaturesKelvin[cellIndex];
        cell.densityKilogramsPerCubicMeter = archivedState.cellDensitiesKilogramsPerCubicMeter[cellIndex];
        cell.liquidMassFraction = archivedState.cellLiquidMassFractions[cellIndex];
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            ++restoredWetCells;
            restoredMaximumLiquidFraction = std::max(restoredMaximumLiquidFraction, cell.liquidMassFraction);
        }
    }
    patch.wetCellCount = restoredWetCells;
    patch.maximumLiquidFractionInPatch = restoredMaximumLiquidFraction;
    patch.hasActiveMobileFlow = restoredWetCells > 0U;
    patch.state.edgeUnitDischargesSquareMetersPerSecond = archivedState.edgeUnitDischargesSquareMetersPerSecond;
    patch.localElapsedSeconds = archivedState.localElapsedSeconds;
    patch.completedCanonicalSubsteps = archivedState.completedCanonicalSubsteps;
    patch.lastSimulationClock = archivedState.lastSimulationClock;
    patch.cumulativeLedger = archivedState.cumulativeLedger;
    applyPatchAstronomicalForcing(patch, patch.lastSimulationClock, workQueue);
    markCommittedTileStateDigest(patch);
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch
