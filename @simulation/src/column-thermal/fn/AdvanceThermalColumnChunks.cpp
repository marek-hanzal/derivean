// Cohesive parallel thermal substep dispatcher (260 lines): coordinates snow/climate refresh, BSE radiogenic balance,
// deterministic 64-column tiled thermal + Highway lithosphere evolution, and compensated core/flux accumulation.
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-thermal/fn/UpdateColumnLithosphereTileHighway.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnThermal::detail {
namespace {

void accumulateCompensatedEnergy(double& totalJoules, double& compensationJoules, double incrementJoules) noexcept {
    const double nextTotal = totalJoules + incrementJoules;
    if (std::abs(totalJoules) >= std::abs(incrementJoules)) {
        compensationJoules += (totalJoules - nextTotal) + incrementJoules;
    } else {
        compensationJoules += (incrementJoules - nextTotal) + totalJoules;
    }
    totalJoules = nextTotal;
}

} // namespace

std::expected<double, std::string> advanceThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, ThermalEvolutionContext& context, const ThermalSubstepForcing& substep,
    std::span<const double> latitudeFactors, std::size_t chunkSize, std::span<ColumnThermalTotals> chunkTotals,
    std::stop_token cancellation, core::WorkQueue* workQueue,
    columnClimate::StepClimateTransferCache* stepClimateCache) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Column thermal evolution cancelled");
    }

    const std::uint32_t count = columns.columnCount();
    const double coreTemperatureSubstepStart = columns.core.temperatureKelvin;
    scratchMemory::ScopedPooledVector<double> terrestrialSnowCoverScratch(count);
    auto& terrestrialSnowCoverFraction = terrestrialSnowCoverScratch.get();
    terrestrialSnowCoverFraction.clear();
    bool hasPrecomputedSurfaceScan = false;
    constexpr double hotSnowFreeMeanTemperatureThresholdKelvin = 380.0;
    constexpr double hotSnowFreeMinimumTemperatureThresholdKelvin = 300.0;
    const bool surfaceHotAndSnowFree =
        context.currentMeanSurfaceTemperatureKelvin > hotSnowFreeMeanTemperatureThresholdKelvin &&
        context.currentMinimumSurfaceTemperatureKelvin > hotSnowFreeMinimumTemperatureThresholdKelvin;
    const bool skipSnowEvaluation = surfaceHotAndSnowFree && !context.cachedLateralHasAnySnowCover;
    if (context.atmosphereActive && !columns.parameters.uniformInsolationControl && !skipSnowEvaluation &&
        (context.totalSpatialSurfaceWaterMassKilograms > 0.0 ||
         columns.atmosphere.condensedSurfaceWaterMassKilograms > 0.0)) {
        context.meanBareBondAlbedo = columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
            columns, latitudeFactors, context.atmosphereActive, context.totalSpatialSurfaceWaterMassKilograms,
            terrestrialSnowCoverFraction, workQueue, &context.surfaceScan, context.currentMeanSurfaceTemperatureKelvin);
        hasPrecomputedSurfaceScan = (context.surfaceScan.waterDepthMeters.size() == count);
    }

    double substepGreenhouseBlanketing = 1.0;
    double substepInfraredOpticalDepth = 0.0;
    double substepAtmosphericShortwaveAlbedo = 0.0;
    double substepGlobalEffectiveBondAlbedo = context.meanBareBondAlbedo;
    if (context.atmosphereActive) {
        const auto radiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
            context.currentMeanSurfaceTemperatureKelvin, context.meanBareBondAlbedo,
            context.totalSpatialSurfaceWaterMassKilograms);
        substepGreenhouseBlanketing = radiative.greenhouseBlanketingFactor;
        substepInfraredOpticalDepth = radiative.infraredOpticalDepth;
        substepAtmosphericShortwaveAlbedo = radiative.atmosphericShortwaveAlbedo;
        substepGlobalEffectiveBondAlbedo = radiative.effectiveBondAlbedo;
    }

    const bool hasActiveOceanCirculation = (context.activeOceanCirculationField != nullptr) &&
                                           context.activeOceanCirculationField->hasActiveOceanCirculation;
    const bool hasLateralClimateTransport = !context.hasHotAtmosphericMagmaSkin && !context.hasActiveFluidLidMelt &&
                                            (context.atmosphereActive || hasActiveOceanCirculation);
    const columnClimate::LateralClimateThermalForcing* activeLateralForcing =
        hasLateralClimateTransport
            ? refreshCachedLateralClimateForcing(columns, context, substep.solarConstantWattsPerSquareMeter,
                                                 substepGreenhouseBlanketing, substepInfraredOpticalDepth,
                                                 substepAtmosphericShortwaveAlbedo, substepGlobalEffectiveBondAlbedo,
                                                 substep.durationSeconds, latitudeFactors, terrestrialSnowCoverFraction,
                                                 hasPrecomputedSurfaceScan, workQueue, stepClimateCache)
            : nullptr;

    const double* latitudeFactorData = latitudeFactors.empty() ? nullptr : latitudeFactors.data();
    const double* localGreenhouseData =
        (activeLateralForcing != nullptr && activeLateralForcing->localGreenhouseFactor.size() == count)
            ? activeLateralForcing->localGreenhouseFactor.data()
            : nullptr;
    // Pair cached lateral heat flux strictly with the snow-cover field used when solving it so a local snow-line flip
    // between refreshes never mismatches absorbed solar flux against stale lateral convergence.
    const double* snowCoverData =
        (activeLateralForcing != nullptr && activeLateralForcing->terrestrialSnowCoverFraction.size() == count)
            ? activeLateralForcing->terrestrialSnowCoverFraction.data()
            : (terrestrialSnowCoverFraction.size() == count ? terrestrialSnowCoverFraction.data() : nullptr);
    const double* lateralHeatFluxData = nullptr;
    if (activeLateralForcing != nullptr && activeLateralForcing->lateralHeatFluxWattsPerSquareMeter.size() == count) {
        lateralHeatFluxData = activeLateralForcing->lateralHeatFluxWattsPerSquareMeter.data();
    } else if (!hasLateralClimateTransport && !columns.parameters.uniformInsolationControl &&
               (context.atmosphereActive || context.hasAnyMoltenSurfaceColumn)) {
        const std::span<const double> activeSnowCover =
            snowCoverData != nullptr ? std::span<const double>(snowCoverData, count) : std::span<const double>{};
        refreshCachedMagmaOceanLateralHeatFlux(columns, context, substep.solarConstantWattsPerSquareMeter,
                                               substepGreenhouseBlanketing, substepInfraredOpticalDepth,
                                               substepAtmosphericShortwaveAlbedo, substepGlobalEffectiveBondAlbedo,
                                               latitudeFactors, activeSnowCover, workQueue);
        if (context.magmaOceanLateralHeatFluxWattsPerSquareMeter.size() == count) {
            lateralHeatFluxData = context.magmaOceanLateralHeatFluxWattsPerSquareMeter.data();
        }
    }

    // Exact globally convecting depleted-mantle silicate radiogenic mass balance (Lyubetskaya & Korenaga 2007;
    // Rudnick & Gao 2003; docs/credits.md): crustal U/Th/K enrichment is drawn from the well-mixed global silicate
    // mantle reservoir so moving continents do not artificially refrigerate the mantle column beneath them by -90 K.
    ThermalSubstepForcing balancedSubstep = substep;
    const double totalSilicateMassKilograms =
        context.totalMantleMassKilograms + context.totalBasaltMassKilograms + context.totalFelsicMassKilograms;
    const double globalSilicateRadiogenicJoules =
        totalSilicateMassKilograms * substep.bulkSilicateRadiogenicJoulesPerKilogram;
    const double rawGlobalCrustRadiogenicJoules =
        context.totalBasaltMassKilograms * substep.basaltRadiogenicJoulesPerKilogram +
        context.totalFelsicMassKilograms * substep.felsicRadiogenicJoulesPerKilogram;
    balancedSubstep.crustalRadiogenicScaleFactor =
        (rawGlobalCrustRadiogenicJoules > globalSilicateRadiogenicJoules && rawGlobalCrustRadiogenicJoules > 0.0)
            ? (globalSilicateRadiogenicJoules / rawGlobalCrustRadiogenicJoules)
            : 1.0;
    const double globalDepletedMantleRadiogenicJoules =
        std::max(0.0, globalSilicateRadiogenicJoules -
                          balancedSubstep.crustalRadiogenicScaleFactor * rawGlobalCrustRadiogenicJoules);
    balancedSubstep.depletedMantleRadiogenicJoulesPerKilogram =
        context.totalMantleMassKilograms > 0.0
            ? (globalDepletedMantleRadiogenicJoules / context.totalMantleMassKilograms)
            : 0.0;

    const double surfaceInfraredTransmission =
        context.atmosphereActive ? std::exp(-std::min(std::max(substepInfraredOpticalDepth, 0.0), 80.0)) : 1.0;

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum radiatedSum{};
            world::CompensatedSum solarSum{};
            world::CompensatedSum radiogenicSum{};
            world::CompensatedSum coreExtractedSum{};
            world::CompensatedSum weightedTemperatureSum{};
            world::CompensatedSum weightedBareAlbedoSum{};
            world::CompensatedSum weightedLiquidFractionSum{};
            double localMinimumSurfaceTemperature = std::numeric_limits<double>::infinity();
            std::array<double, thermalLithosphereTileSize> tileCrustThicknessMeters{};
            std::array<double, thermalLithosphereTileSize> tileEndMantleLiquidFractions{};
            for (std::size_t tileBegin = beginIndex; tileBegin < endIndex; tileBegin += thermalLithosphereTileSize) {
                if (cancellation.stop_requested()) {
                    return;
                }
                const std::size_t tileEnd = std::min(tileBegin + thermalLithosphereTileSize, endIndex);
                const std::size_t tileCount = tileEnd - tileBegin;
                for (std::size_t localIndex = 0U; localIndex < tileCount; ++localIndex) {
                    const std::size_t columnIndex = tileBegin + localIndex;
                    const double rawLatitudeFactor =
                        latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0;
                    const double localGreenhouse =
                        localGreenhouseData != nullptr ? localGreenhouseData[columnIndex] : substepGreenhouseBlanketing;
                    const double lateralHeatFlux =
                        lateralHeatFluxData != nullptr ? lateralHeatFluxData[columnIndex] : 0.0;
                    const double snowCover = snowCoverData != nullptr ? snowCoverData[columnIndex] : 0.0;
                    const ColumnThermalTotals columnTotals = evolveSingleThermalColumnSubstep(
                        columns, static_cast<std::uint32_t>(columnIndex), context.totalSolidAngle,
                        context.coreAreaSquareMeters, context.coreBoundaryLayerThicknessMeters,
                        context.mantleDepthMeters, context.lowerMantleAdiabatMultiplier,
                        context.basaltTurbulentConvectiveBasePrefactor, context.mantleTurbulentConvectiveBasePrefactor,
                        coreTemperatureSubstepStart, rawLatitudeFactor, localGreenhouse, surfaceInfraredTransmission,
                        substepAtmosphericShortwaveAlbedo, context.meanBareBondAlbedo, substepGlobalEffectiveBondAlbedo,
                        lateralHeatFlux, snowCover, context.atmosphereActive, balancedSubstep,
                        &tileCrustThicknessMeters[localIndex], &tileEndMantleLiquidFractions[localIndex]);
                    world::accumulate(radiatedSum, columnTotals.radiatedEnergyJoules);
                    world::accumulate(solarSum, columnTotals.solarInputEnergyJoules);
                    world::accumulate(radiogenicSum, columnTotals.radiogenicHeatJoules);
                    world::accumulate(coreExtractedSum, columnTotals.coreHeatExtractedJoules);
                    world::accumulate(weightedTemperatureSum, columnTotals.weightedSurfaceTemperature);
                    world::accumulate(weightedBareAlbedoSum, columnTotals.weightedBareBondAlbedo);
                    world::accumulate(weightedLiquidFractionSum, columnTotals.weightedLiquidFraction);
                    localMinimumSurfaceTemperature =
                        std::min(localMinimumSurfaceTemperature, columnTotals.minimumSurfaceTemperatureKelvin);
                }
                advanceColumnLithosphereAndKeelTileHighway(columns, tileBegin, tileCount, tileCrustThicknessMeters,
                                                           tileEndMantleLiquidFractions,
                                                           balancedSubstep.durationSeconds);
            }
            chunkTotals[chunkIndex] = ColumnThermalTotals{
                .radiatedEnergyJoules = world::combined(radiatedSum),
                .solarInputEnergyJoules = world::combined(solarSum),
                .radiogenicHeatJoules = world::combined(radiogenicSum),
                .coreHeatExtractedJoules = world::combined(coreExtractedSum),
                .weightedSurfaceTemperature = world::combined(weightedTemperatureSum),
                .weightedBareBondAlbedo = world::combined(weightedBareAlbedoSum),
                .weightedLiquidFraction = world::combined(weightedLiquidFractionSum),
                .minimumSurfaceTemperatureKelvin = localMinimumSurfaceTemperature,
            };
        });
    if (cancellation.stop_requested()) {
        return std::unexpected("Column thermal evolution cancelled");
    }

    world::CompensatedSum radiatedSum{};
    world::CompensatedSum solarSum{};
    world::CompensatedSum radiogenicSum{};
    world::CompensatedSum coreExtractedSum{};
    world::CompensatedSum weightedTemperatureSum{};
    world::CompensatedSum weightedBareAlbedoSum{};
    world::CompensatedSum weightedLiquidFractionSum{};
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    for (const auto& chunk : chunkTotals) {
        world::accumulate(radiatedSum, chunk.radiatedEnergyJoules);
        world::accumulate(solarSum, chunk.solarInputEnergyJoules);
        world::accumulate(radiogenicSum, chunk.radiogenicHeatJoules);
        world::accumulate(coreExtractedSum, chunk.coreHeatExtractedJoules);
        world::accumulate(weightedTemperatureSum, chunk.weightedSurfaceTemperature);
        world::accumulate(weightedBareAlbedoSum, chunk.weightedBareBondAlbedo);
        world::accumulate(weightedLiquidFractionSum, chunk.weightedLiquidFraction);
        minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, chunk.minimumSurfaceTemperatureKelvin);
    }
    accumulateCompensatedEnergy(columns.core.internalEnergyJoules, columns.core.internalEnergyCompensationJoules,
                                -world::combined(coreExtractedSum));
    columns.core.temperatureKelvin =
        (columns.core.internalEnergyJoules + columns.core.internalEnergyCompensationJoules) /
        std::max(context.coreHeatCapacityJoulesPerKelvin, 1.0);
    accumulateCompensatedEnergy(columns.cumulativeRadiatedEnergyJoules,
                                columns.cumulativeRadiatedEnergyCompensationJoules, world::combined(radiatedSum));
    accumulateCompensatedEnergy(columns.cumulativeSolarInputEnergyJoules,
                                columns.cumulativeSolarInputEnergyCompensationJoules, world::combined(solarSum));
    accumulateCompensatedEnergy(columns.cumulativeRadiogenicHeatJoules,
                                columns.cumulativeRadiogenicHeatCompensationJoules, world::combined(radiogenicSum));
    context.currentMeanSurfaceTemperatureKelvin = world::combined(weightedTemperatureSum) / context.totalSolidAngle;
    context.currentMinimumSurfaceTemperatureKelvin = minimumSurfaceTemperature;
    context.currentMeanLiquidFraction = world::combined(weightedLiquidFractionSum) / context.totalSolidAngle;
    context.meanBareBondAlbedo =
        std::clamp(world::combined(weightedBareAlbedoSum) / context.totalSolidAngle, 0.0, 0.95);
    if (context.needsCirculationContrastRefresh) {
        context.needsCirculationContrastRefresh = false;
        context.hasCachedLateralForcing = false;
        if (stepClimateCache != nullptr) {
            stepClimateCache->hasSurfaceWindField = false;
            stepClimateCache->hasOceanCirculationField = false;
            stepClimateCache->hasLateralClimateForcing = false;
        }
        populateThermalClimateCirculationFields(columns, substep.endSeconds, context, workQueue, stepClimateCache);
    }
    return substepGreenhouseBlanketing;
}

} // namespace derivean::simulation::columnThermal::detail
