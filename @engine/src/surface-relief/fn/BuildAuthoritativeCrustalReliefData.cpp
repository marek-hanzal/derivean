// Cohesive authoritative crustal relief data extractor and 2-entry cache (317 lines): extracts unified
// surface elevations, skin temperatures, stratigraphy, crater index, and optical properties in parallel.
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/ExtractAuthoritativeMoltenSurface.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <numbers>
#include <thread>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr std::size_t reliefExtractionCellChunkSize = 2048U;
constexpr std::size_t parallelReliefExtractionMinimumCells = 16384U;

[[nodiscard]] double computeCharacteristicCellSpacingMeters(double planetRadiusMeters,
                                                            std::uint32_t cellCount) noexcept {
    if (!(planetRadiusMeters > 0.0) || cellCount == 0U) {
        return 0.0;
    }
    return planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
}

[[nodiscard]] std::size_t computeSharedReliefWorkerCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 6U);
}

struct CachedAuthoritativeReliefEntry {
    std::weak_ptr<const void> crustalSurfaceOwner;
    std::weak_ptr<const void> matterFieldsOwner;
    const void* crustalSurfacePointer = nullptr;
    const void* matterFieldsPointer = nullptr;
    std::uint64_t planetSeed = 0U;
    std::uint64_t crustalSurfaceRevision = 0U;
    std::uint64_t matterRevision = 0U;
    double meanSurfaceRadiusMeters = 0.0;
    std::shared_ptr<const AuthoritativeCrustalReliefData> data;
};

struct AuthoritativeReliefCacheState {
    std::mutex mutex;
    std::array<CachedAuthoritativeReliefEntry, 2U> entries{};
    std::size_t nextSlot = 0U;
};

[[nodiscard]] AuthoritativeReliefCacheState& authoritativeReliefCache() {
    static AuthoritativeReliefCacheState state{};
    return state;
}

template <typename Callback>
void runWithOptionalSharedWorkQueue(core::WorkQueue* explicitWorkQueue, std::size_t taskCount, Callback&& callback) {
    if (taskCount <= 1U) {
        for (std::size_t taskIndex = 0U; taskIndex < taskCount; ++taskIndex) {
            callback(taskIndex);
        }
        return;
    }
    if (explicitWorkQueue != nullptr) {
        explicitWorkQueue->runBatch(taskCount, std::forward<Callback>(callback));
        return;
    }
    static std::mutex sharedQueueMutex;
    static core::WorkQueue sharedQueue{computeSharedReliefWorkerCount()};
    std::unique_lock<std::mutex> lock(sharedQueueMutex, std::try_to_lock);
    if (lock.owns_lock()) {
        sharedQueue.runBatch(taskCount, std::forward<Callback>(callback));
        return;
    }
    for (std::size_t taskIndex = 0U; taskIndex < taskCount; ++taskIndex) {
        callback(taskIndex);
    }
}

[[nodiscard]] AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefDataInternal(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue) {
    AuthoritativeCrustalReliefData data{};
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return data;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& mantleGrid = *matter.grid;
    const double meanRadiusMeters = matter.reference.meanSurfaceRadiusMeters;
    data.meanSurfaceRadiusMeters = meanRadiusMeters;
    data.planetSeed = snapshot.planetSeed;
    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const auto mantleMoltenStates = evaluateMantleColumnMoltenStates(snapshot, componentLaws);

    if (hasUsableCrustalSurfaceState(snapshot)) {
        const auto& sharedCrustalOwner =
            snapshot.crustalSurface ? snapshot.crustalSurface : snapshot.sample->continuation.crustalSurface;
        const auto& crustalSurface = *sharedCrustalOwner;
        const auto hierarchy =
            simulation::sphericalMultigrid::acquireSphericalGridHierarchy(crustalSurface.subdivisionLevel);
        const auto mapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
            crustalSurface.mantleSubdivisionLevel, crustalSurface.subdivisionLevel);
        if (hierarchy && mapping && !hierarchy->gridsByLevel.empty() &&
            hierarchy->gridsByLevel.back()->totalCellCount == crustalSurface.cellCount &&
            mapping->surfaceCellCount == crustalSurface.cellCount &&
            mapping->mantleColumnCount == mantleGrid.totalCellCount) {
            const auto& surfaceGrid = hierarchy->gridsByLevel.back();
            const std::uint32_t cellCount = crustalSurface.cellCount;
            const SpeciesOpticalLookup opticalLookup = buildSpeciesOpticalLookup(componentLaws);
            const auto speciesLookup = simulation::crustalSurface::buildSpeciesPropertyLookup(componentLaws);

            data.surfaceGrid = surfaceGrid;
            data.mantleMapping = mapping;
            data.crustalSurface = sharedCrustalOwner;
            data.characteristicCellSpacingMeters = computeCharacteristicCellSpacingMeters(meanRadiusMeters, cellCount);
            data.sourceCrustalSurfaceRevision = crustalSurface.revision;
            data.usesCrustalSurfaceGrid = true;
            data.cellElevationsMeters.resize(cellCount);
            data.cellHorizonElevationsMeters.resize(cellCount);
            data.cellSurfaceTemperaturesKelvin.resize(cellCount);
            data.cellPlasticDamages.resize(cellCount);
            data.cellSlopeMagnitudes.resize(cellCount);
            data.cellTopMatteAlbedosRgb.resize(cellCount);
            data.cellStratigraphy.resize(cellCount);

            const auto extractChunk = [&](std::size_t chunkIndex) noexcept {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * reliefExtractionCellChunkSize);
                const std::uint32_t endCell = std::min<std::uint32_t>(
                    cellCount, beginCell + static_cast<std::uint32_t>(reliefExtractionCellChunkSize));
                for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                    const auto summary = extractSingleCrustalCellReliefSummary(
                        crustalSurface, *surfaceGrid, speciesLookup, opticalLookup, meanRadiusMeters, cellIndex);
                    data.cellElevationsMeters[cellIndex] = summary.elevationMeters;
                    data.cellHorizonElevationsMeters[cellIndex] = summary.horizonElevationMeters;
                    data.cellSurfaceTemperaturesKelvin[cellIndex] = summary.skinTemperatureKelvin;
                    data.cellPlasticDamages[cellIndex] = summary.plasticDamage;
                    data.cellSlopeMagnitudes[cellIndex] = summary.slopeMagnitude;
                    data.cellStratigraphy[cellIndex] = summary.stratigraphy;
                    data.cellTopMatteAlbedosRgb[cellIndex] = summary.topMatteAlbedoRgb;
                }
            };
            const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + reliefExtractionCellChunkSize - 1U) /
                                           reliefExtractionCellChunkSize;
            if (cellCount >= parallelReliefExtractionMinimumCells || workQueue != nullptr) {
                runWithOptionalSharedWorkQueue(workQueue, chunkCount, extractChunk);
            } else {
                for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                    extractChunk(chunkIndex);
                }
            }

            // Extract authoritative per-cell molten fluid depth, liquid fraction, EOS melting window, and 1-ring
            // shoreline adjacency strictly from simulation mantle columns + CrustalSurfaceState fluid inventories.
            AuthoritativeMoltenSurfaceFields moltenFields = extractAuthoritativeMoltenSurfaceFields(
                *surfaceGrid, data.cellSurfaceTemperaturesKelvin, mantleMoltenStates, mapping.get(), &crustalSurface,
                &speciesLookup);
            data.hasAuthoritativeMoltenSurface = moltenFields.hasAnyMoltenSurface;
            data.cellMobileFluidDepthMeters = std::move(moltenFields.cellMobileFluidDepthMeters);
            data.cellLiquidMassFractions = std::move(moltenFields.cellLiquidMassFractions);
            data.cellSolidusTemperaturesKelvin = std::move(moltenFields.cellSolidusTemperaturesKelvin);
            data.cellLiquidusTemperaturesKelvin = std::move(moltenFields.cellLiquidusTemperaturesKelvin);
            data.cellMeltPercolationThresholds = std::move(moltenFields.cellMeltPercolationThresholds);
            data.cellHasNearbyMoltenFluid = std::move(moltenFields.cellHasNearbyMoltenFluid);

            // Alias authoritative ImpactCraterCatalog via shared_ptr aliasing constructor (zero copy!) and build
            // derived spatial acceleration index once for all views and queries.
            auto spatialIndex = std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(
                simulation::crustalImpacts::buildImpactCraterSpatialIndex(*surfaceGrid, meanRadiusMeters,
                                                                          crustalSurface.impactCatalog));
            if (spatialIndex->hasAnyActiveCraters) {
                data.impactCatalog = std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog>(
                    sharedCrustalOwner, &crustalSurface.impactCatalog);
                data.impactSpatialIndex = std::move(spatialIndex);
            }
            return data;
        }
    }

    // Fallback for minimal synthetic test fixtures that lack CrustalSurfaceState.
    const std::uint32_t columnCount = mantleGrid.totalCellCount;
    data.surfaceGrid = matter.grid;
    data.characteristicCellSpacingMeters = computeCharacteristicCellSpacingMeters(meanRadiusMeters, columnCount);
    data.cellElevationsMeters.resize(columnCount, 0.0);
    data.cellSurfaceTemperaturesKelvin.resize(columnCount, 0.0);
    data.cellTopMatteAlbedosRgb.resize(columnCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto properties = readSurfaceColumnProperties(snapshot, columnIndex);
        data.cellElevationsMeters[columnIndex] = properties.elevationMeters;
        data.cellSurfaceTemperaturesKelvin[columnIndex] = properties.temperatureKelvin;
        data.cellTopMatteAlbedosRgb[columnIndex] = properties.matteAlbedoRgb;
    }
    AuthoritativeMoltenSurfaceFields fallbackMoltenFields = extractAuthoritativeMoltenSurfaceFields(
        mantleGrid, data.cellSurfaceTemperaturesKelvin, mantleMoltenStates, nullptr, nullptr, nullptr);
    data.hasAuthoritativeMoltenSurface = fallbackMoltenFields.hasAnyMoltenSurface;
    data.cellMobileFluidDepthMeters = std::move(fallbackMoltenFields.cellMobileFluidDepthMeters);
    data.cellLiquidMassFractions = std::move(fallbackMoltenFields.cellLiquidMassFractions);
    data.cellSolidusTemperaturesKelvin = std::move(fallbackMoltenFields.cellSolidusTemperaturesKelvin);
    data.cellLiquidusTemperaturesKelvin = std::move(fallbackMoltenFields.cellLiquidusTemperaturesKelvin);
    data.cellMeltPercolationThresholds = std::move(fallbackMoltenFields.cellMeltPercolationThresholds);
    data.cellHasNearbyMoltenFluid = std::move(fallbackMoltenFields.cellHasNearbyMoltenFluid);
    return data;
}

} // namespace

const simulation::crustalSurface::CrustalSurfaceState* findAuthoritativeCrustalSurfaceState(
    const planetRun::Snapshot& snapshot) noexcept {
    if (snapshot.crustalSurface) {
        return snapshot.crustalSurface.get();
    }
    if (snapshot.sample && snapshot.sample->continuation.crustalSurface) {
        return snapshot.sample->continuation.crustalSurface.get();
    }
    return nullptr;
}

bool hasUsableCrustalSurfaceState(const planetRun::Snapshot& snapshot) noexcept {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return false;
    }
    const auto* crustalSurface = findAuthoritativeCrustalSurfaceState(snapshot);
    if (crustalSurface == nullptr || crustalSurface->cellCount == 0U || crustalSurface->subdivisionLevel == 0U) {
        return false;
    }
    const auto& mantleGrid = *snapshot.sample->matter->grid;
    if (crustalSurface->mantleSubdivisionLevel != mantleGrid.subdivisionLevel) {
        return false;
    }
    const std::size_t cellCount = crustalSurface->cellCount;
    if (crustalSurface->surfaceElevationMeters.size() != cellCount ||
        crustalSurface->surfaceSkinTemperatureKelvin.size() != cellCount ||
        crustalSurface->plasticDamage.size() != cellCount) {
        return false;
    }
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        if (crustalSurface->layerThicknessMeters[layerIndex].size() != cellCount ||
            crustalSurface->layerPrimarySpeciesKeys[layerIndex].size() != cellCount ||
            crustalSurface->layerSecondarySpeciesKeys[layerIndex].size() != cellCount ||
            crustalSurface->layerSecondaryFractionBytes[layerIndex].size() != cellCount) {
            return false;
        }
    }
    return true;
}

std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue) {
    if (!hasUsableCrustalSurfaceState(snapshot)) {
        return std::make_shared<const AuthoritativeCrustalReliefData>(
            buildAuthoritativeCrustalReliefDataInternal(snapshot, workQueue));
    }

    const auto& sharedCrustalOwner =
        snapshot.crustalSurface ? snapshot.crustalSurface : snapshot.sample->continuation.crustalSurface;
    const auto& matter = *snapshot.sample->matter;
    const void* crustalPointer = sharedCrustalOwner.get();
    const void* fieldsPointer = matter.fields.get();
    const std::uint64_t planetSeed = snapshot.planetSeed;
    const std::uint64_t crustalRevision = sharedCrustalOwner->revision;
    const std::uint64_t matterRevision = matter.fields->revision;
    const double meanRadiusMeters = matter.reference.meanSurfaceRadiusMeters;

    auto& cache = authoritativeReliefCache();
    {
        const std::lock_guard lock(cache.mutex);
        for (const auto& entry : cache.entries) {
            if (entry.data && entry.crustalSurfacePointer == crustalPointer &&
                entry.matterFieldsPointer == fieldsPointer && entry.planetSeed == planetSeed &&
                entry.crustalSurfaceRevision == crustalRevision && entry.matterRevision == matterRevision &&
                entry.meanSurfaceRadiusMeters == meanRadiusMeters &&
                entry.crustalSurfaceOwner.lock().get() == crustalPointer &&
                entry.matterFieldsOwner.lock().get() == fieldsPointer) {
                return entry.data;
            }
        }
    }

    auto built = std::make_shared<const AuthoritativeCrustalReliefData>(
        buildAuthoritativeCrustalReliefDataInternal(snapshot, workQueue));
    {
        const std::lock_guard lock(cache.mutex);
        cache.entries[cache.nextSlot] = CachedAuthoritativeReliefEntry{
            .crustalSurfaceOwner = sharedCrustalOwner,
            .matterFieldsOwner = matter.fields,
            .crustalSurfacePointer = crustalPointer,
            .matterFieldsPointer = fieldsPointer,
            .planetSeed = planetSeed,
            .crustalSurfaceRevision = crustalRevision,
            .matterRevision = matterRevision,
            .meanSurfaceRadiusMeters = meanRadiusMeters,
            .data = built,
        };
        cache.nextSlot = (cache.nextSlot + 1U) % cache.entries.size();
    }
    return built;
}

AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                   core::WorkQueue* workQueue) {
    const auto acquired = acquireAuthoritativeCrustalReliefData(snapshot, workQueue);
    return acquired ? *acquired : AuthoritativeCrustalReliefData{};
}

} // namespace derivean::engine::surfaceExplorer
