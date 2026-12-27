#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/schema/LateralClimateHeatTransportInputs.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-thermal/fn/EvaluateMagmaOceanLateralHeatTransport.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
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
    thread_local std::vector<double> terrestrialSnowCoverFraction;
    terrestrialSnowCoverFraction.clear();
    bool hasPrecomputedSurfaceScan = false;
    if (context.atmosphereActive && !columns.parameters.uniformInsolationControl &&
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

    const bool hasLateralClimateTransport =
        !context.hasHotAtmosphericMagmaSkin && !context.hasActiveFluidLidMelt &&
        (context.atmosphereActive || context.oceanCirculationField.hasActiveOceanCirculation);
    const columnClimate::LateralClimateThermalForcing* activeLateralForcing = nullptr;
    if (hasLateralClimateTransport) {
        const bool steamTransientRegime =
            context.currentMeanSurfaceTemperatureKelvin > postSolidificationSteamResolutionTemperatureKelvin;
        const double temperatureRefreshThresholdKelvin = steamTransientRegime ? 2.0 : 0.5;
        const double relativeRefreshThreshold = steamTransientRegime ? 0.02 : 0.005;
        const double albedoRefreshThreshold = steamTransientRegime ? 0.008 : 0.002;
        bool anyLocalSnowCoverShifted = false;
        if (context.hasCachedLateralForcing && terrestrialSnowCoverFraction.size() == count &&
            context.cachedLateralForcing.terrestrialSnowCoverFraction.size() == count) {
            constexpr double localSnowRefreshThreshold = 0.12;
            const double* cachedSnow = context.cachedLateralForcing.terrestrialSnowCoverFraction.data();
            for (std::uint32_t cellIndex = 0U; cellIndex < count; ++cellIndex) {
                if (std::abs(terrestrialSnowCoverFraction[cellIndex] - cachedSnow[cellIndex]) >=
                    localSnowRefreshThreshold) {
                    anyLocalSnowCoverShifted = true;
                    break;
                }
            }
        }
        const bool needsLateralRefresh =
            !context.hasCachedLateralForcing || anyLocalSnowCoverShifted ||
            context.substepsSinceLateralForcingRefresh >= 10U ||
            std::abs(context.currentMeanSurfaceTemperatureKelvin - context.cachedLateralMeanTemperatureKelvin) >=
                temperatureRefreshThresholdKelvin ||
            std::abs(substepGreenhouseBlanketing - context.cachedLateralGreenhouseFactor) >=
                relativeRefreshThreshold * std::max(context.cachedLateralGreenhouseFactor, 1.0) ||
            std::abs(substep.solarConstantWattsPerSquareMeter -
                     context.cachedLateralSolarConstantWattsPerSquareMeter) >=
                relativeRefreshThreshold * std::max(context.cachedLateralSolarConstantWattsPerSquareMeter, 1.0) ||
            std::abs(context.meanBareBondAlbedo - context.cachedLateralBareBondAlbedo) >= albedoRefreshThreshold;
        if (needsLateralRefresh) {
            const columnClimate::LateralClimateHeatTransportInputs heatInputs{
                .solarConstantWattsPerSquareMeter = substep.solarConstantWattsPerSquareMeter,
                .baseGreenhouseBlanketingFactor = substepGreenhouseBlanketing,
                .atmosphericInfraredOpticalDepth = substepInfraredOpticalDepth,
                .atmosphericShortwaveAlbedo = substepAtmosphericShortwaveAlbedo,
                .meanBareBondAlbedo = context.meanBareBondAlbedo,
                .globalEffectiveBondAlbedo = substepGlobalEffectiveBondAlbedo,
                .meanSurfaceTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin,
                .totalSpatialSurfaceWaterMassKilograms = context.totalSpatialSurfaceWaterMassKilograms,
                .latitudeInsolationFactors = latitudeFactors,
                .precomputedTerrestrialSnowCoverFraction = terrestrialSnowCoverFraction,
                .precomputedSurfaceScan = hasPrecomputedSurfaceScan ? &context.surfaceScan : nullptr,
                .atmosphereActive = context.atmosphereActive,
            };
            context.cachedLateralForcing = columnClimate::evaluateLateralClimateHeatTransport(
                columns, context.surfaceWindField, context.oceanCirculationField, heatInputs, workQueue,
                &context.lateralClimateWorkspace);
            context.hasCachedLateralForcing = true;
            context.cachedLateralMeanTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin;
            context.cachedLateralGreenhouseFactor = substepGreenhouseBlanketing;
            context.cachedLateralSolarConstantWattsPerSquareMeter = substep.solarConstantWattsPerSquareMeter;
            context.cachedLateralBareBondAlbedo = context.meanBareBondAlbedo;
            context.substepsSinceLateralForcingRefresh = 0U;
        } else {
            ++context.substepsSinceLateralForcingRefresh;
        }
        activeLateralForcing = &context.cachedLateralForcing;
    }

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
        evaluateMagmaOceanLateralHeatFlux(
            columns, context.atmosphereActive, context.mantleDepthMeters, substep.solarConstantWattsPerSquareMeter,
            substepGreenhouseBlanketing, substepInfraredOpticalDepth, substepAtmosphericShortwaveAlbedo,
            context.meanBareBondAlbedo, substepGlobalEffectiveBondAlbedo, latitudeFactors, activeSnowCover,
            context.magmaOceanAbsorbedSolarFluxScratch, context.magmaOceanRedistributionEfficiencyScratch,
            context.magmaOceanLateralHeatFluxWattsPerSquareMeter, workQueue);
        if (context.magmaOceanLateralHeatFluxWattsPerSquareMeter.size() == count) {
            lateralHeatFluxData = context.magmaOceanLateralHeatFluxWattsPerSquareMeter.data();
        }
    }

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum radiatedSum{};
            world::CompensatedSum solarSum{};
            world::CompensatedSum radiogenicSum{};
            world::CompensatedSum coreExtractedSum{};
            world::CompensatedSum weightedTemperatureSum{};
            world::CompensatedSum weightedBareAlbedoSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (cancellation.stop_requested()) {
                    return;
                }
                const double rawLatitudeFactor = latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0;
                const double localGreenhouse =
                    localGreenhouseData != nullptr ? localGreenhouseData[columnIndex] : substepGreenhouseBlanketing;
                const double lateralHeatFlux = lateralHeatFluxData != nullptr ? lateralHeatFluxData[columnIndex] : 0.0;
                const double snowCover = snowCoverData != nullptr ? snowCoverData[columnIndex] : 0.0;
                const ColumnThermalTotals columnTotals = evolveSingleThermalColumnSubstep(
                    columns, static_cast<std::uint32_t>(columnIndex), context.totalSolidAngle,
                    context.coreAreaSquareMeters, context.coreBoundaryLayerThicknessMeters, context.mantleDepthMeters,
                    coreTemperatureSubstepStart, rawLatitudeFactor, localGreenhouse, substepInfraredOpticalDepth,
                    substepAtmosphericShortwaveAlbedo, context.meanBareBondAlbedo, substepGlobalEffectiveBondAlbedo,
                    lateralHeatFlux, snowCover, context.atmosphereActive, substep);
                world::accumulate(radiatedSum, columnTotals.radiatedEnergyJoules);
                world::accumulate(solarSum, columnTotals.solarInputEnergyJoules);
                world::accumulate(radiogenicSum, columnTotals.radiogenicHeatJoules);
                world::accumulate(coreExtractedSum, columnTotals.coreHeatExtractedJoules);
                world::accumulate(weightedTemperatureSum, columnTotals.weightedSurfaceTemperature);
                world::accumulate(weightedBareAlbedoSum, columnTotals.weightedBareBondAlbedo);
            }
            chunkTotals[chunkIndex] = ColumnThermalTotals{
                .radiatedEnergyJoules = world::combined(radiatedSum),
                .solarInputEnergyJoules = world::combined(solarSum),
                .radiogenicHeatJoules = world::combined(radiogenicSum),
                .coreHeatExtractedJoules = world::combined(coreExtractedSum),
                .weightedSurfaceTemperature = world::combined(weightedTemperatureSum),
                .weightedBareBondAlbedo = world::combined(weightedBareAlbedoSum),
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
    for (const auto& chunk : chunkTotals) {
        world::accumulate(radiatedSum, chunk.radiatedEnergyJoules);
        world::accumulate(solarSum, chunk.solarInputEnergyJoules);
        world::accumulate(radiogenicSum, chunk.radiogenicHeatJoules);
        world::accumulate(coreExtractedSum, chunk.coreHeatExtractedJoules);
        world::accumulate(weightedTemperatureSum, chunk.weightedSurfaceTemperature);
        world::accumulate(weightedBareAlbedoSum, chunk.weightedBareBondAlbedo);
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
    context.meanBareBondAlbedo =
        std::clamp(world::combined(weightedBareAlbedoSum) / context.totalSolidAngle, 0.0, 0.95);
    if (context.needsCirculationContrastRefresh) {
        context.needsCirculationContrastRefresh = false;
        context.hasCachedLateralForcing = false;
        if (stepClimateCache != nullptr) {
            stepClimateCache->hasSurfaceWindField = false;
            stepClimateCache->hasOceanCirculationField = false;
        }
        populateThermalClimateCirculationFields(columns, substep.endSeconds, context, workQueue, stepClimateCache);
    }
    return substepGreenhouseBlanketing;
}

} // namespace derivean::simulation::columnThermal::detail
