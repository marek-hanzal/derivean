#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/PopulateHydrosphereWindWaveFields.hpp"
#include "surface-relief/fn/PopulateSurfaceProcessReliefFields.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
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

AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                   core::WorkQueue* workQueue,
                                                                   bool buildImpactSpatialIndex) {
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
    data.hydrosphere.cellWaterDepthMeters.resize(count, 0.0f);
    data.hydrosphere.cellWaterSurfaceElevationMeters.resize(count, 0.0);
    data.hydrosphere.cellSurfaceIceFraction.resize(count, 0.0f);
    data.hydrosphere.cellSeaIceThicknessMeters.resize(count, 0.0f);
    data.cellPlasticDamages.resize(count, 0.0f);
    data.cellSlopeMagnitudes.resize(count, 0.0f);
    data.cellTopMatteAlbedosRgb.resize(count);

    data.cellMobileFluidDepthMeters.resize(count, 0.0f);
    data.cellLiquidMassFractions.resize(count, 0.0f);
    data.cellSolidusTemperaturesKelvin.resize(count, 0.0f);
    data.cellLiquidusTemperaturesKelvin.resize(count, 0.0f);
    data.cellMeltPercolationThresholds.resize(
        count, static_cast<float>(simulation::planetColumns::crustMeltPercolationThreshold));
    data.cellHasNearbyMoltenFluid.resize(count, 0U);
    data.cellSolidifiedBasaltCrustWeight.resize(count, 0.0f);

    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = simulation::planetColumns::computeDeterministicChunkCount(count, chunkSize);

    struct ChunkPresenceFlags {
        std::uint8_t molten = 0U;
        std::uint8_t partialMelt = 0U;
        std::uint8_t solidifiedBasalt = 0U;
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

    const bool hasColumnImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == count;
    const double moltenPercolationOnset =
        std::max(0.0, simulation::planetColumns::crustMeltPercolationThreshold - 0.02);

    simulation::planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localAnyMolten = 0U;
            std::uint8_t localAnyPartialMelt = 0U;
            std::uint8_t localAnySolidifiedBasalt = 0U;
            std::uint8_t localAnySurfaceWater = 0U;
            std::uint8_t localAnySeaIce = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const double elevation = columns.elevationMeters[columnIndex];
                const double temperature = columns.surfaceTemperatureKelvin[columnIndex];
                const double cellArea = grid.cellAreasSquareMeters[columnIndex];
                const double waterDepthMeters =
                    (cellArea > 0.0 && columns.waterMassKilograms[columnIndex] > 0.0)
                        ? (columns.waterMassKilograms[columnIndex] /
                           (cellArea * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                        : 0.0;
                data.hydrosphere.cellWaterDepthMeters[columnIndex] = static_cast<float>(waterDepthMeters);
                data.hydrosphere.cellWaterSurfaceElevationMeters[columnIndex] = elevation + waterDepthMeters;
                if (waterDepthMeters > 0.0) {
                    localAnySurfaceWater = 1U;
                    const double iceFraction = std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0);
                    const double iceThicknessMeters =
                        columns.surfaceIceMassKilograms[columnIndex] > 0.0
                            ? (columns.surfaceIceMassKilograms[columnIndex] /
                               (cellArea * simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter))
                            : 0.0;
                    if (iceFraction > 0.0 && iceThicknessMeters > 0.0) {
                        data.hydrosphere.cellSurfaceIceFraction[columnIndex] = static_cast<float>(iceFraction);
                        data.hydrosphere.cellSeaIceThicknessMeters[columnIndex] =
                            static_cast<float>(iceThicknessMeters);
                        localAnySeaIce = 1U;
                    }
                }
                const auto bulkCrust =
                    simulation::planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
                const auto phase = simulation::planetColumns::computeCrustPhaseProperties(bulkCrust.felsicMassFraction,
                                                                                          bulkCrust.ironMassFraction);
                const double bulkLiquidMassFraction =
                    bulkCrust.totalMassKilograms > 0.0
                        ? std::clamp(columns.surfaceLiquidFraction[columnIndex], 0.0, 1.0)
                        : 0.0;

                data.cellElevationsMeters[columnIndex] = elevation;
                data.cellHorizonElevationsMeters[columnIndex] = elevation;
                data.cellSurfaceTemperaturesKelvin[columnIndex] = temperature;
                const double brittleDamage = std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
                data.cellPlasticDamages[columnIndex] = static_cast<float>(brittleDamage);
                data.cellTopMatteAlbedosRgb[columnIndex] = computeCrustalMatteSurfaceAlbedoRgb(
                    basaltAlbedo, felsicAlbedo, bulkCrust.felsicSilicateFraction, bulkCrust.ironMassFraction);
                data.cellLiquidMassFractions[columnIndex] = static_cast<float>(bulkLiquidMassFraction);
                if (bulkLiquidMassFraction > 1.0e-5) {
                    localAnyPartialMelt = 1U;
                }
                data.cellSolidusTemperaturesKelvin[columnIndex] = static_cast<float>(phase.solidusTemperatureKelvin);
                data.cellLiquidusTemperaturesKelvin[columnIndex] = static_cast<float>(phase.liquidusTemperatureKelvin);

                if (bulkLiquidMassFraction > simulation::planetColumns::crustMeltPercolationThreshold) {
                    data.cellMobileFluidDepthMeters[columnIndex] = static_cast<float>(
                        std::clamp(bulkCrust.totalThicknessMeters * bulkLiquidMassFraction, 0.0, 200.0));
                    data.cellHasNearbyMoltenFluid[columnIndex] = 1U;
                    localAnyMolten = 1U;
                }

                // Continuous non-phase basalt retention weight (felsic differentiation, impact regolith gardening, and
                // brittle shattering); the complementary liquid-fraction phase ramp [percolation - 0.16, percolation -
                // 0.02] is evaluated at each interpolated sample point in applySolidifiedBasaltCrustOverlay so active
                // molten crust and solidified basalt plates are strictly mutually exclusive across cooling shorelines.
                if (columns.basaltMassKilograms[columnIndex] > 0.0) {
                    const double basaltCompositionWeight =
                        1.0 - magmaCrustSmoothRamp(bulkCrust.felsicSilicateFraction, 0.15, 0.55);
                    const double impactFluence =
                        hasColumnImpactFluence
                            ? std::max(0.0, static_cast<double>(
                                                columns.impactCraters.cellImpactFluencePerSquareKilometer[columnIndex]))
                            : 0.0;
                    const double regolithRetention = 0.35 + 0.65 * std::exp(-impactFluence / 0.35);
                    const double intactFabricRetention = 1.0 - 0.30 * brittleDamage;
                    const float solidifiedRetention = static_cast<float>(
                        std::clamp(basaltCompositionWeight * regolithRetention * intactFabricRetention, 0.0, 1.0));
                    data.cellSolidifiedBasaltCrustWeight[columnIndex] = solidifiedRetention;
                    if (solidifiedRetention > 1.0e-4f && bulkLiquidMassFraction < moltenPercolationOnset) {
                        localAnySolidifiedBasalt = 1U;
                    }
                }
            }
            chunkFlags[chunkIndex] = ChunkPresenceFlags{
                .molten = localAnyMolten,
                .partialMelt = localAnyPartialMelt,
                .solidifiedBasalt = localAnySolidifiedBasalt,
                .surfaceWater = localAnySurfaceWater,
                .seaIce = localAnySeaIce,
            };
        });

    bool anyMolten = false;
    bool anyPartialMelt = false;
    bool anySolidifiedBasalt = false;
    bool anySurfaceWater = false;
    bool anySeaIce = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        anyMolten = anyMolten || (chunkFlags[chunkIndex].molten != 0U);
        anyPartialMelt = anyPartialMelt || (chunkFlags[chunkIndex].partialMelt != 0U);
        anySolidifiedBasalt = anySolidifiedBasalt || (chunkFlags[chunkIndex].solidifiedBasalt != 0U);
        anySurfaceWater = anySurfaceWater || (chunkFlags[chunkIndex].surfaceWater != 0U);
        anySeaIce = anySeaIce || (chunkFlags[chunkIndex].seaIce != 0U);
    }
    data.hasAnyPartialMelt = anyPartialMelt;
    data.hasSolidifiedBasaltCrust = anySolidifiedBasalt;
    data.hasAuthoritativeSurfaceWater = anySurfaceWater;
    data.hasAuthoritativeSeaIce = anySeaIce;
    populateHydrosphereWindWaveFields(snapshot, anySurfaceWater, workQueue, data.hydrosphere);
    populateSurfaceProcessReliefFields(snapshot, anySurfaceWater, workQueue, data);

    if (anyMolten && grid.cellNeighborIndices.size() == count && grid.cellPolygonVertexCounts.size() == count) {
        std::vector<std::uint8_t> expandedMolten = data.cellHasNearbyMoltenFluid;
        simulation::planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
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
            });
        data.cellHasNearbyMoltenFluid = std::move(expandedMolten);
    }
    data.hasAuthoritativeMoltenSurface = anyMolten;
    if (buildImpactSpatialIndex) {
        auto spatialIndex =
            simulation::crustalImpacts::buildImpactCraterSpatialIndex(grid, meanRadiusMeters, columns.impactCraters);
        if (spatialIndex.hasAnyActiveCraters) {
            // Copy only the active ImpactCraterCatalog instead of aliasing snapshot.sample->columns so the static
            // cache's weak_ptr<const void> owner expires cleanly without pinning the entire PlanetColumns snapshot.
            data.impactCatalog =
                std::make_shared<const simulation::crustalImpacts::ImpactCraterCatalog>(columns.impactCraters);
            data.impactSpatialIndex =
                std::make_shared<const simulation::crustalImpacts::ImpactCraterSpatialIndex>(std::move(spatialIndex));
        }
    }
    return data;
}

} // namespace derivean::engine::surfaceExplorer
