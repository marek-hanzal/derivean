#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalFastOrbitalLiveAlbedo.hpp"
#include "surface-relief/fn/InternalReliefBufferLifecycle.hpp"
#include "surface-relief/fn/InternalSolidifiedBasaltRetention.hpp"
#include "surface-relief/fn/PopulateHydrosphereWindWaveFields.hpp"
#include "surface-relief/fn/PopulateSurfaceProcessReliefFields.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] bool hasAnyCatalogCratersOrFluence(const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
                                                 std::uint32_t cellCount) noexcept {
    if (!catalog.macroCraters.empty()) {
        return true;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (simulation::crustalImpacts::readCellMaximumActiveFluence(catalog, cellIndex) > 0.0) {
            return true;
        }
    }
    return false;
}

} // namespace

AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                   core::WorkQueue* workQueue,
                                                                   bool buildImpactSpatialIndex,
                                                                   bool includeProcessReliefFields) {
    AuthoritativeCrustalReliefData data{};
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return data;
    }

    const auto& sharedColumns = snapshot.sample->columns;
    const auto& columns = *sharedColumns;
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    const double meanRadiusMeters = snapshot.reference.meanSurfaceRadiusMeters > 0.0
                                        ? snapshot.reference.meanSurfaceRadiusMeters
                                        : columns.parameters.referenceRadiusMeters;

    PlanetarySurfaceRelief& relief = data.relief;
    relief.grid = columns.grid;
    relief.referenceRadiusMeters = meanRadiusMeters;
    relief.characteristicCellSpacingMeters =
        meanRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(count));
    relief.planetSeed = snapshot.planetSeed;
    relief.sourceRunIdentity = snapshot.runIdentity;
    relief.sourceMatterRevision = columns.revision;
    relief.sourceCrustalSurfaceRevision = columns.revision;
    relief.interpolateDelaunay = true;

    detail::allocateAuthoritativeReliefCellBuffers(relief, count);

    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = simulation::planetColumns::computeDeterministicChunkCount(count, chunkSize);

    struct ChunkPresenceFlags {
        std::uint8_t molten = 0U;
        std::uint8_t partialMelt = 0U;
        std::uint8_t surfaceWater = 0U;
        std::uint8_t seaIce = 0U;
    };

    simulation::planetColumns::DeterministicChunkBuffer<ChunkPresenceFlags> chunkFlagsBuffer(chunkCount);
    ChunkPresenceFlags* chunkFlags = chunkFlagsBuffer.data();

    const auto& basaltEquation = simulation::thermodynamics::basaltEquationOfState;
    const auto& felsicEquation = simulation::thermodynamics::felsicEquationOfState;
    const glm::vec3 basaltAlbedo{static_cast<float>(basaltEquation.matteAlbedoRed),
                                 static_cast<float>(basaltEquation.matteAlbedoGreen),
                                 static_cast<float>(basaltEquation.matteAlbedoBlue)};
    const glm::vec3 felsicAlbedo{static_cast<float>(felsicEquation.matteAlbedoRed),
                                 static_cast<float>(felsicEquation.matteAlbedoGreen),
                                 static_cast<float>(felsicEquation.matteAlbedoBlue)};

    simulation::planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localAnyMolten = 0U;
            std::uint8_t localAnyPartialMelt = 0U;
            std::uint8_t localAnySurfaceWater = 0U;
            std::uint8_t localAnySeaIce = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const double rawElevation = columns.elevationMeters[columnIndex];
                const double elevation = std::isfinite(rawElevation) ? rawElevation : 0.0;
                const double temperature = columns.surfaceTemperatureKelvin[columnIndex];
                const float temperatureFloat =
                    (std::isfinite(temperature) && temperature > 0.0) ? static_cast<float>(temperature) : 0.0f;
                const double cellArea = grid.cellAreasSquareMeters[columnIndex];
                const double waterDepthMeters =
                    (cellArea > 0.0 && columns.waterMassKilograms[columnIndex] > 0.0)
                        ? (columns.waterMassKilograms[columnIndex] /
                           (cellArea * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                        : 0.0;
                relief.hydrosphere.cellWaterDepthMeters[columnIndex] = static_cast<float>(waterDepthMeters);
                relief.hydrosphere.cellWaterSurfaceElevationMeters[columnIndex] = elevation + waterDepthMeters;
                if (waterDepthMeters > 0.0) {
                    localAnySurfaceWater = 1U;
                    const double iceFraction = std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0);
                    const double iceThicknessMeters =
                        columns.surfaceIceMassKilograms[columnIndex] > 0.0
                            ? (columns.surfaceIceMassKilograms[columnIndex] /
                               (cellArea * simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter))
                            : 0.0;
                    if (iceFraction > 0.0 && iceThicknessMeters > 0.0) {
                        relief.hydrosphere.cellSurfaceIceFraction[columnIndex] = static_cast<float>(iceFraction);
                        relief.hydrosphere.cellSeaIceThicknessMeters[columnIndex] =
                            static_cast<float>(iceThicknessMeters);
                        localAnySeaIce = 1U;
                    }
                }
                const auto bulkCrust =
                    simulation::planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
                const auto phase = simulation::planetColumns::computeCrustPhaseProperties(bulkCrust.felsicMassFraction,
                                                                                          bulkCrust.ironMassFraction);
                const double effectiveSurfaceLiquidFraction =
                    bulkCrust.totalMassKilograms > 0.0 ? readColumnEffectiveSurfaceLiquidFraction(columns, columnIndex)
                                                       : 0.0;

                relief.cellElevationsMeters[columnIndex] = elevation;
                relief.cellColumns[columnIndex] = makeSurfaceVoxelColumn(elevation);
                relief.cellSurfaceTemperaturesKelvin[columnIndex] =
                    std::isfinite(temperatureFloat) ? temperatureFloat : 0.0f;
                const double brittleDamage = std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
                relief.cellPlasticDamages[columnIndex] = static_cast<float>(brittleDamage);
                relief.cellMatteAlbedoRgb[columnIndex] = computeCrustalMatteSurfaceAlbedoRgb(
                    basaltAlbedo, felsicAlbedo, bulkCrust.felsicSilicateFraction, bulkCrust.ironMassFraction);
                relief.cellLiquidMassFractions[columnIndex] = static_cast<float>(effectiveSurfaceLiquidFraction);
                if (effectiveSurfaceLiquidFraction > 1.0e-5) {
                    localAnyPartialMelt = 1U;
                }
                relief.cellSolidusTemperaturesKelvin[columnIndex] = static_cast<float>(phase.solidusTemperatureKelvin);
                relief.cellLiquidusTemperaturesKelvin[columnIndex] =
                    static_cast<float>(phase.liquidusTemperatureKelvin);

                if (effectiveSurfaceLiquidFraction > simulation::planetColumns::crustMeltPercolationThreshold) {
                    relief.cellMobileFluidDepthMeters[columnIndex] = static_cast<float>(
                        std::clamp(bulkCrust.totalThicknessMeters * effectiveSurfaceLiquidFraction, 0.0, 200.0));
                    relief.cellHasNearbyMoltenFluid[columnIndex] = 1U;
                    localAnyMolten = 1U;
                }
            }
            chunkFlags[chunkIndex] = ChunkPresenceFlags{
                .molten = localAnyMolten,
                .partialMelt = localAnyPartialMelt,
                .surfaceWater = localAnySurfaceWater,
                .seaIce = localAnySeaIce,
            };
        });

    bool anyMolten = false;
    bool anyPartialMelt = false;
    bool anySurfaceWater = false;
    bool anySeaIce = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        anyMolten = anyMolten || (chunkFlags[chunkIndex].molten != 0U);
        anyPartialMelt = anyPartialMelt || (chunkFlags[chunkIndex].partialMelt != 0U);
        anySurfaceWater = anySurfaceWater || (chunkFlags[chunkIndex].surfaceWater != 0U);
        anySeaIce = anySeaIce || (chunkFlags[chunkIndex].seaIce != 0U);
    }
    data.hasAnyPartialMelt = anyPartialMelt;
    relief.hasAuthoritativeSurfaceWater = anySurfaceWater;
    relief.hasAuthoritativeSeaIce = anySeaIce;

    if (includeProcessReliefFields) {
        const double elapsedSeconds = snapshot.sample ? snapshot.sample->time.elapsedSeconds.toDouble() : 0.0;
        const bool hasAtmosphere =
            columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
        const simulation::columnClimate::TwoDimensionalSurfaceWindField sharedSurfaceWindField =
            hasAtmosphere ? simulation::columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds,
                                                                                         workQueue, false)
                          : simulation::columnClimate::TwoDimensionalSurfaceWindField{};

        populateHydrosphereWindWaveFields(snapshot, anySurfaceWater, sharedSurfaceWindField, workQueue,
                                          relief.hydrosphere);
        populateSurfaceProcessReliefFields(snapshot, anySurfaceWater, sharedSurfaceWindField, workQueue, data);
    } else {
        detail::populateFastOrbitalLivePlaybackAlbedo(columns, anySurfaceWater, chunkSize, workQueue, relief);
    }
    relief.hasSolidifiedBasaltCrust =
        detail::populateSolidifiedBasaltCrustWeights(columns, chunkSize, workQueue, relief);

    detail::finalizeAuthoritativeReliefConditionalBuffers(grid, count, chunkSize, workQueue, anyMolten, anyPartialMelt,
                                                          anySurfaceWater, anySeaIce, relief);
    if (buildImpactSpatialIndex) {
        auto spatialIndex =
            simulation::crustalImpacts::buildImpactCraterSpatialIndex(grid, meanRadiusMeters, columns.impactCraters);
        if (spatialIndex.hasAnyActiveCraters) {
            relief.impactCatalog = std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog>(
                sharedColumns, &sharedColumns->impactCraters);
            relief.impactSpatialIndex =
                std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(std::move(spatialIndex));
        }
        data.hasImpactSpatialIndex = true;
    } else {
        data.hasImpactSpatialIndex = !hasAnyCatalogCratersOrFluence(columns.impactCraters, count);
    }
    refreshPlanetarySurfaceReliefBounds(relief);
    return data;
}

} // namespace derivean::engine::surfaceExplorer
