#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <numbers>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

struct CachedAuthoritativeReliefEntry {
    std::weak_ptr<const void> columnsOwner;
    const void* columnsPointer = nullptr;
    std::uint64_t planetSeed = 0U;
    std::uint64_t revision = 0U;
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

} // namespace

AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                   core::WorkQueue* /*workQueue*/) {
    AuthoritativeCrustalReliefData data{};
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return data;
    }

    const auto& columns = *snapshot.columns();
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    const double meanRadiusMeters = snapshot.reference.meanSurfaceRadiusMeters > 0.0
                                        ? snapshot.reference.meanSurfaceRadiusMeters
                                        : columns.parameters.referenceRadiusMeters;

    data.surfaceGrid = columns.grid;
    data.meanSurfaceRadiusMeters = meanRadiusMeters;
    data.characteristicCellSpacingMeters =
        meanRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(count));
    data.planetSeed = snapshot.planetSeed;
    data.sourceCrustalSurfaceRevision = columns.revision;
    data.usesCrustalSurfaceGrid = false;

    data.cellElevationsMeters.resize(count, 0.0);
    data.cellHorizonElevationsMeters.resize(count, 0.0);
    data.cellSurfaceTemperaturesKelvin.resize(count, 0.0);
    data.cellPlasticDamages.resize(count, 0.0f);
    data.cellSlopeMagnitudes.resize(count, 0.0f);
    data.cellTopMatteAlbedosRgb.resize(count);

    data.cellMobileFluidDepthMeters.resize(count, 0.0f);
    data.cellLiquidMassFractions.resize(count, 0.0f);
    data.cellSolidusTemperaturesKelvin.resize(
        count, static_cast<float>(simulation::planetColumns::crustSolidusTemperatureKelvin));
    data.cellLiquidusTemperaturesKelvin.resize(
        count, static_cast<float>(simulation::planetColumns::crustLiquidusTemperatureKelvin));
    data.cellMeltPercolationThresholds.resize(
        count, static_cast<float>(simulation::planetColumns::crustMeltPercolationThreshold));
    data.cellHasNearbyMoltenFluid.resize(count, 0U);

    bool anyMolten = false;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const auto properties = readSurfaceColumnProperties(snapshot, columnIndex);
        data.cellElevationsMeters[columnIndex] = properties.elevationMeters;
        data.cellHorizonElevationsMeters[columnIndex] = properties.elevationMeters;
        data.cellSurfaceTemperaturesKelvin[columnIndex] = properties.temperatureKelvin;
        data.cellPlasticDamages[columnIndex] =
            static_cast<float>(std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0));
        data.cellTopMatteAlbedosRgb[columnIndex] = properties.matteAlbedoRgb;

        const auto bulkCrust = simulation::planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
        const double silicateLiquidFraction = std::clamp(columns.surfaceLiquidFraction[columnIndex], 0.0, 1.0);
        const double bulkLiquidMassFraction =
            bulkCrust.totalMassKilograms > 0.0
                ? std::clamp((bulkCrust.silicateMassKilograms * silicateLiquidFraction) / bulkCrust.totalMassKilograms,
                             0.0, 1.0)
                : 0.0;
        data.cellLiquidMassFractions[columnIndex] = static_cast<float>(bulkLiquidMassFraction);
        if (silicateLiquidFraction > simulation::planetColumns::crustMeltPercolationThreshold) {
            const double cellAreaSquareMeters = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
            const double silicateThicknessMeters =
                (columns.basaltMassKilograms[columnIndex] /
                 (simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellAreaSquareMeters)) +
                (columns.felsicMassKilograms[columnIndex] /
                 (simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellAreaSquareMeters));
            data.cellMobileFluidDepthMeters[columnIndex] =
                static_cast<float>(std::clamp(silicateThicknessMeters * silicateLiquidFraction, 0.0, 200.0));
            data.cellHasNearbyMoltenFluid[columnIndex] = 1U;
            anyMolten = true;
        }
    }

    if (anyMolten && grid.cellNeighborIndices.size() == count && grid.cellPolygonVertexCounts.size() == count) {
        std::vector<std::uint8_t> expandedMolten = data.cellHasNearbyMoltenFluid;
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            if (data.cellHasNearbyMoltenFluid[columnIndex] != 0U) {
                continue;
            }
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
                if (neighborIndex < count && data.cellHasNearbyMoltenFluid[neighborIndex] != 0U) {
                    expandedMolten[columnIndex] = 1U;
                    break;
                }
            }
        }
        data.cellHasNearbyMoltenFluid = std::move(expandedMolten);
    }
    data.hasAuthoritativeMoltenSurface = anyMolten;
    auto spatialIndex =
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(grid, meanRadiusMeters, columns.impactCraters);
    if (spatialIndex.hasAnyActiveCraters) {
        // Copy only the active ImpactCraterCatalog instead of aliasing snapshot.sample->columns so the static cache's
        // weak_ptr<const void> owner expires cleanly without pinning the entire PlanetColumns snapshot in memory.
        data.impactCatalog =
            std::make_shared<const simulation::crustalImpacts::ImpactCraterCatalog>(columns.impactCraters);
        data.impactSpatialIndex =
            std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(std::move(spatialIndex));
    }
    return data;
}

std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue) {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    const auto& sharedColumns = snapshot.sample->columns;
    const void* columnsPointer = sharedColumns.get();
    const std::uint64_t revision = sharedColumns->revision;
    const std::uint64_t seed = snapshot.planetSeed;

    auto& cache = authoritativeReliefCache();
    {
        std::scoped_lock lock(cache.mutex);
        for (const auto& entry : cache.entries) {
            if (entry.data && entry.columnsPointer == columnsPointer && !entry.columnsOwner.expired() &&
                entry.revision == revision && entry.planetSeed == seed) {
                return entry.data;
            }
        }
    }

    auto built = std::make_shared<const AuthoritativeCrustalReliefData>(
        buildAuthoritativeCrustalReliefData(snapshot, workQueue));
    {
        std::scoped_lock lock(cache.mutex);
        auto& slot = cache.entries[cache.nextSlot];
        cache.nextSlot = (cache.nextSlot + 1U) % cache.entries.size();
        slot = CachedAuthoritativeReliefEntry{
            .columnsOwner = sharedColumns,
            .columnsPointer = columnsPointer,
            .planetSeed = seed,
            .revision = revision,
            .data = built,
        };
    }
    return built;
}

} // namespace derivean::engine::surfaceExplorer
