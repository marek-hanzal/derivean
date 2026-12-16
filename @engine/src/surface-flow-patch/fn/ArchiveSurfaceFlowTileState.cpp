#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"

#include <cstddef>

namespace derivean::engine::surfaceFlowPatch {

ArchivedSurfaceFlowTileState archiveLocalSurfaceFlowPatch(const LocalSurfaceFlowPatch& patch) {
    const std::size_t cellCount = patch.state.cells.size();
    ArchivedSurfaceFlowTileState archived{};
    archived.tileKey = patch.tileKey;
    archived.gridSideCells = patch.gridSideCells;
    archived.localElapsedSeconds = patch.localElapsedSeconds;
    archived.completedCanonicalSubsteps = patch.completedCanonicalSubsteps;
    archived.lastSimulationClock = patch.lastSimulationClock;
    archived.enableAstronomicalForcing = patch.enableAstronomicalForcing;
    archived.cumulativeLedger = patch.cumulativeLedger;

    archived.cellBedElevationsMeters.resize(cellCount);
    archived.cellMobileDepthsMeters.resize(cellCount);
    archived.cellAccretedBedThicknessesMeters.resize(cellCount);
    archived.cellTemperaturesKelvin.resize(cellCount);
    archived.cellSkinTemperaturesKelvin.resize(cellCount);
    archived.cellDensitiesKilogramsPerCubicMeter.resize(cellCount);
    archived.cellLiquidMassFractions.resize(cellCount);
    archived.cellIronFractions = patch.cellIronFractions;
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
    return archived;
}

bool restoreArchivedSurfaceFlowTile(LocalSurfaceFlowPatch& patch, const ArchivedSurfaceFlowTileState& archivedState,
                                    const planetRun::Snapshot& planetSnapshot, core::WorkQueue* workQueue) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter) {
        return false;
    }
    const double radiusMeters = planetSnapshot.sample->matter->reference.meanSurfaceRadiusMeters;
    const auto baseClock = planetSnapshot.sample->time.elapsedSeconds.toSimulationClock();
    const glm::dvec3 canonicalCenter = computeWorldSurfaceFlowTileCenterDirection(archivedState.tileKey, radiusMeters);

    patch = {};
    patch.tileKey = archivedState.tileKey;
    patch.enableAstronomicalForcing = archivedState.enableAstronomicalForcing;
    initializeLocalSurfaceFlowPatch(patch, planetSnapshot, canonicalCenter, baseClock, nullptr, 0U, false);

    const std::size_t expectedCells = patch.state.cells.size();
    const std::size_t expectedEdges = patch.state.edgeUnitDischargesSquareMetersPerSecond.size();
    if (!patch.hasActiveMobileFlow || patch.gridSideCells != archivedState.gridSideCells ||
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

    patch.cellSkinTemperaturesKelvin.resize(expectedCells);
    for (std::size_t cellIndex = 0U; cellIndex < expectedCells; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
        cell.bedElevationMeters = archivedState.cellBedElevationsMeters[cellIndex];
        cell.mobileDepthMeters = archivedState.cellMobileDepthsMeters[cellIndex];
        cell.accretedBedThicknessMeters = archivedState.cellAccretedBedThicknessesMeters[cellIndex];
        cell.temperatureKelvin = archivedState.cellTemperaturesKelvin[cellIndex];
        patch.cellSkinTemperaturesKelvin[cellIndex] = archivedState.cellSkinTemperaturesKelvin[cellIndex];
        cell.densityKilogramsPerCubicMeter = archivedState.cellDensitiesKilogramsPerCubicMeter[cellIndex];
        cell.liquidMassFraction = archivedState.cellLiquidMassFractions[cellIndex];
    }
    patch.state.edgeUnitDischargesSquareMetersPerSecond = archivedState.edgeUnitDischargesSquareMetersPerSecond;
    patch.localElapsedSeconds = archivedState.localElapsedSeconds;
    patch.completedCanonicalSubsteps = archivedState.completedCanonicalSubsteps;
    patch.lastSimulationClock = archivedState.lastSimulationClock;
    patch.cumulativeLedger = archivedState.cumulativeLedger;
    applyPatchAstronomicalForcing(patch, patch.lastSimulationClock, workQueue);
    return true;
}

void evictAndArchiveOldestTilesAboveLimit(PersistentSurfaceFlowStore& store, bool targetActiveState, std::size_t limit,
                                          const WorldSurfaceFlowTileKey& protectedKey) {
    while (true) {
        std::size_t matchingCount = 0U;
        auto oldestIterator = store.tiles.end();
        for (auto iterator = store.tiles.begin(); iterator != store.tiles.end(); ++iterator) {
            if (iterator->second.patch.hasActiveMobileFlow != targetActiveState) {
                continue;
            }
            ++matchingCount;
            if (iterator->first == protectedKey) {
                continue;
            }
            if (oldestIterator == store.tiles.end() ||
                iterator->second.lastAccessSequence < oldestIterator->second.lastAccessSequence) {
                oldestIterator = iterator;
            }
        }
        if (matchingCount <= limit || oldestIterator == store.tiles.end()) {
            return;
        }
        if (targetActiveState) {
            // Preserve evolved authoritative fluid, crust, flux, clock, and ledger state losslessly in cold storage.
            store.archivedTiles[oldestIterator->first] = archiveLocalSurfaceFlowPatch(oldestIterator->second.patch);
            ++store.evictedActiveTileCount;
        }
        store.tiles.erase(oldestIterator);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
