// Cohesive hydrologic climate forcing pass (269 lines): boiling-mask exclusion, 2D wind-coupled Clausius-Clapeyron
// evaporation, zero-precipitation cryosphere context fallback, and Budyko atmospheric moisture precipitation routing.
#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

struct EvaporationChunkTotals {
    double evaporatedMassKilograms = 0.0;
    double steadyWetEvaporationVolumeRate = 0.0;
    double weightedPotentialEvaporation = 0.0;
    double potentialEvaporationArea = 0.0;
};

[[nodiscard]] bool tryDistributeCondensateWithCachedWeights(
    std::uint32_t cellCount, std::span<const std::uint8_t> subBoilingMask,
    const columnClimate::StepClimateTransferCache& stepClimateCache, double globalCondensateMassKilograms,
    std::vector<double>& routedColumnWaterMassInOut) noexcept {
    if (!stepClimateCache.hasNormalizedPrecipitationWeights ||
        stepClimateCache.normalizedPrecipitationWeights.size() != cellCount || subBoilingMask.size() != cellCount) {
        return false;
    }
    const auto subBoilingSignature = columnClimate::computeActiveOceanMaskSignatureFromMask(subBoilingMask);
    if (subBoilingSignature.activeCellCount != stepClimateCache.precipitationSubBoilingCellCount ||
        subBoilingSignature.maskHash != stepClimateCache.precipitationSubBoilingMaskHash) {
        return false;
    }
    world::CompensatedSum activeWeightSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] != 0U) {
            const double weight = stepClimateCache.normalizedPrecipitationWeights[cellIndex];
            if (weight > 0.0) {
                world::accumulate(activeWeightSum, weight);
            }
        }
    }
    const double totalActiveWeight = world::combined(activeWeightSum);
    if (!(totalActiveWeight > 0.0) || !std::isfinite(totalActiveWeight)) {
        return false;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] != 0U) {
            const double weight = stepClimateCache.normalizedPrecipitationWeights[cellIndex];
            if (weight > 0.0) {
                routedColumnWaterMassInOut[cellIndex] += globalCondensateMassKilograms * (weight / totalActiveWeight);
            }
        }
    }
    return true;
}

} // namespace

HydrologicClimateForcingResult evaluateHydrologicClimateForcing(
    planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    double elapsedSeconds, double durationSeconds, bool applyClimateWeatherCycle,
    std::vector<double>& routedColumnWaterMassOut, std::vector<std::uint8_t>& subBoilingMaskOut,
    core::WorkQueue* workQueue, HydrosphereErosionClimateContext* erosionClimateOut,
    columnClimate::TwoDimensionalSurfaceWindField* surfaceWindFieldOut,
    columnClimate::StepClimateTransferCache* stepClimateCache, std::span<double> routingBedrockElevationsInOut,
    bool applyCoupledWaterLoadIsostasy) {
    HydrologicClimateForcingResult result{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Evaluate molten/supercritical exclusion, subcritical Dalton phase equilibration, and local flash boiling.
    const detail::HydrologicBoilingEvaluation boiling =
        detail::evaluateHydrologicBoilingMask(columns, routedColumnWaterMassOut, subBoilingMaskOut, workQueue,
                                              routingBedrockElevationsInOut, applyCoupledWaterLoadIsostasy);
    result.drainedCondensateBufferMassKilograms = boiling.drainedBufferMassKilograms;
    result.boiledWaterMassKilograms = boiling.boiledWaterMassKilograms;
    result.boiledEntireInventoryToVapor = boiling.boiledEntireInventoryToVapor;
    if (boiling.boiledEntireInventoryToVapor || !boiling.hasSubBoilingSurface) {
        return result;
    }

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const bool hasPendingCondensate =
        (boiling.drainedBufferMassKilograms > 0.0) || (boiling.localFlashBoiledMassKilograms > 0.0);
    if ((!atmosphereActive && !hasPendingCondensate) || (!applyClimateWeatherCycle && !hasPendingCondensate)) {
        return result;
    }

    const double globalCondensateMass = boiling.drainedBufferMassKilograms + boiling.localFlashBoiledMassKilograms;
    // Post-flexure fast path: drain incremental thermal-half-2 condensate directly with Hydrosphere #1's exact
    // Budyko-filtered precipitation weights without re-solving Wind + Moisture BiCGSTAB.
    if (!applyClimateWeatherCycle && hasPendingCondensate && stepClimateCache != nullptr) {
        if (tryDistributeCondensateWithCachedWeights(cellCount, subBoilingMaskOut, *stepClimateCache,
                                                     globalCondensateMass, routedColumnWaterMassOut)) {
            if (columns.parameters.enableAtmosphere && boiling.drainedBufferMassKilograms > 0.0) {
                columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
            }
            result.precipitatedWaterMassKilograms = globalCondensateMass;
            return result;
        }
    }

    // 2. Physical Clausius-Clapeyron evaporation strictly from wet sub-boiling columns (0.0 on dry cells), coupled to
    //    local 2D surface wind speed when not in uniformInsolationControl.
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double referenceSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(referenceEvaporationTemperatureKelvin);
    const double baseAerodynamicWindFactor =
        detail::computeEvaporationAerodynamicWindFactor(columns.atmosphere.surfacePressurePascals);
    const bool computeStreamfunctionForStepCache = (stepClimateCache != nullptr) && applyClimateWeatherCycle;
    columnClimate::TwoDimensionalSurfaceWindField surfaceWindField =
        atmosphereActive ? columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue,
                                                                            computeStreamfunctionForStepCache)
                         : columnClimate::TwoDimensionalSurfaceWindField{};
    if (surfaceWindFieldOut != nullptr) {
        *surfaceWindFieldOut = surfaceWindField;
    }
    if (computeStreamfunctionForStepCache && atmosphereActive &&
        surfaceWindField.windSpeedTenMetersPerSecond.size() == cellCount) {
        const auto windOceanSignature =
            columnClimate::computeActiveOceanMaskSignature(columns, surfaceWindField.meanSurfaceTemperatureKelvin);
        columnClimate::recordCachedSurfaceWind(*stepClimateCache, columns, surfaceWindField, windOceanSignature,
                                               surfaceWindField.meanSurfaceTemperatureKelvin,
                                               columns.atmosphere.surfacePressurePascals);
    }

    thread_local std::vector<double> potentialEvaporationMetersPerSecond;
    thread_local std::vector<double> evaporativeFluxKilogramsPerSquareMeter;
    potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
    evaporativeFluxKilogramsPerSquareMeter.assign(cellCount, 0.0);
    double* potentialEvaporationData = potentialEvaporationMetersPerSecond.data();
    double* evaporativeFluxData = evaporativeFluxKilogramsPerSquareMeter.data();

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<EvaporationChunkTotals> chunkTotalsBuffer(chunkCount);
    EvaporationChunkTotals* chunkTotals = chunkTotalsBuffer.data();
    const bool extractEvaporation = applyClimateWeatherCycle && atmosphereActive && (durationSeconds > 0.0);
    const bool uniformInsolation = columns.parameters.uniformInsolationControl;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localEvaporatedMass{};
            world::CompensatedSum localSteadyWetVolumeRate{};
            world::CompensatedSum localWeightedPotential{};
            world::CompensatedSum localPotentialArea{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                if (subBoilingMaskOut[cellIndex] == 0U) {
                    continue;
                }
                const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double localAerodynamicWindFactor = detail::resolveColumnEvaporationAerodynamicFactor(
                    baseAerodynamicWindFactor, surfaceWindField, cellIndex, columns.waterMassKilograms[cellIndex] > 0.0,
                    uniformInsolation);
                const double potentialRate = detail::evaluatePotentialEvaporationMetersPerSecond(
                    columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceIceFraction[cellIndex],
                    localAerodynamicWindFactor, referenceSaturationPressure);
                potentialEvaporationData[cellIndex] = potentialRate;
                world::accumulate(localWeightedPotential, area * potentialRate);
                world::accumulate(localPotentialArea, area);
                if (!extractEvaporation) {
                    continue;
                }
                const double columnWaterMass = routedColumnWaterMassOut[cellIndex];
                if (!(columnWaterMass > 0.0)) {
                    continue;
                }
                const double workingDepthMeters = columnWaterMass / (area * waterDensity);
                const double availableMoistureSupplyFlux =
                    columnWaterMass / (area * atmosphericMoistureResidenceTimeSeconds);
                const double evaporativeFlux = std::min(waterDensity * potentialRate, availableMoistureSupplyFlux);
                world::accumulate(localSteadyWetVolumeRate, area * (evaporativeFlux / waterDensity));
                const double rawFraction = -std::expm1(-(potentialRate * durationSeconds) / workingDepthMeters);
                const double deepOceanCap = minimumDeepOceanTurnoverCapFraction +
                                            (1.0 - minimumDeepOceanTurnoverCapFraction) *
                                                std::exp(-workingDepthMeters / deepOceanTurnoverScaleDepthMeters);
                const double evaporatedMass = columnWaterMass * std::min(rawFraction, deepOceanCap);
                if (evaporatedMass > 0.0) {
                    routedColumnWaterMassOut[cellIndex] = std::max(0.0, columnWaterMass - evaporatedMass);
                    // Regularize steady-state PDE evaporative source [kg/(m^2*s)] by 9-day atmospheric moisture
                    // residence time (Trenberth 1998) so flux vanishes continuously as water mass -> 0+ while
                    // remaining dt-invariant across deep-time steps (unlike mass/dt which vanishes on Myr steps).
                    evaporativeFluxData[cellIndex] = evaporativeFlux;
                    world::accumulate(localEvaporatedMass, evaporatedMass);
                }
            }
            chunkTotals[chunkIndex] = EvaporationChunkTotals{
                .evaporatedMassKilograms = world::combined(localEvaporatedMass),
                .steadyWetEvaporationVolumeRate = world::combined(localSteadyWetVolumeRate),
                .weightedPotentialEvaporation = world::combined(localWeightedPotential),
                .potentialEvaporationArea = world::combined(localPotentialArea),
            };
        });

    world::CompensatedSum totalEvaporatedMassSum{};
    world::CompensatedSum steadyWetEvaporationVolumeRateSum{};
    world::CompensatedSum weightedPotentialEvaporationSum{};
    world::CompensatedSum potentialEvaporationAreaSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalEvaporatedMassSum, chunkTotals[chunkIndex].evaporatedMassKilograms);
        world::accumulate(steadyWetEvaporationVolumeRateSum, chunkTotals[chunkIndex].steadyWetEvaporationVolumeRate);
        world::accumulate(weightedPotentialEvaporationSum, chunkTotals[chunkIndex].weightedPotentialEvaporation);
        world::accumulate(potentialEvaporationAreaSum, chunkTotals[chunkIndex].potentialEvaporationArea);
    }

    const double totalEvaporatedMass = world::combined(totalEvaporatedMassSum);
    result.evaporatedWaterMassKilograms = totalEvaporatedMass;
    const double totalPrecipitableWaterMass = globalCondensateMass + totalEvaporatedMass;
    if (columns.parameters.enableAtmosphere && boiling.drainedBufferMassKilograms > 0.0) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    }
    if (!(totalPrecipitableWaterMass > 0.0)) {
        // Populate a valid zero-precipitation climate context whenever surface H2O/ice exists without active liquid
        // ocean evaporation (e.g. grounded continental ice sheets on a zero-ocean world warming above freezing) so
        // continental ice sheets can ablate/melt back into surface basins rather than freezing permanently unmeltable.
        if (erosionClimateOut != nullptr && applyClimateWeatherCycle && atmosphereActive) {
            erosionClimateOut->subBoilingMask.assign(subBoilingMaskOut.begin(), subBoilingMaskOut.end());
            erosionClimateOut->potentialEvaporationMetersPerSecond.assign(potentialEvaporationMetersPerSecond.begin(),
                                                                          potentialEvaporationMetersPerSecond.end());
            erosionClimateOut->grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
            erosionClimateOut->equilibriumSnowIceFraction.assign(cellCount, 0.0F);
            erosionClimateOut->equilibriumGlacierFraction.assign(cellCount, 0.0F);
            erosionClimateOut->snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
            erosionClimateOut->surfaceWindField = std::move(surfaceWindField);
            erosionClimateOut->valid = true;
        }
        return result;
    }
    const double meanPotentialRate =
        world::combined(weightedPotentialEvaporationSum) / std::max(world::combined(potentialEvaporationAreaSum), 1.0);
    double steadyPrecipitationVolumeRateCubicMetersPerSecond = world::combined(steadyWetEvaporationVolumeRateSum);
    if (!(steadyPrecipitationVolumeRateCubicMetersPerSecond > 0.0) && globalCondensateMass > 0.0 &&
        boiling.totalSubBoilingAreaSquareMeters > 0.0) {
        const double condensateDepthMeters =
            globalCondensateMass / (boiling.totalSubBoilingAreaSquareMeters * waterDensity);
        const double condensateFluxRate =
            std::min(condensateDepthMeters / atmosphericMoistureResidenceTimeSeconds, meanPotentialRate);
        steadyPrecipitationVolumeRateCubicMetersPerSecond =
            boiling.totalSubBoilingAreaSquareMeters * condensateFluxRate;
    }
    HydrosphereErosionClimateContext* activeErosionClimateOut =
        (applyClimateWeatherCycle && atmosphereActive && steadyPrecipitationVolumeRateCubicMetersPerSecond > 0.0)
            ? erosionClimateOut
            : nullptr;
    detail::distributeAtmosphericPrecipitationMass(
        columns, surfaceWindField, unloadedBedrockElevationMeters, subBoilingMaskOut,
        evaporativeFluxKilogramsPerSquareMeter, potentialEvaporationMetersPerSecond, meanPotentialRate,
        boiling.totalSubBoilingAreaSquareMeters, totalEvaporatedMass, globalCondensateMass, totalPrecipitableWaterMass,
        routedColumnWaterMassOut, workQueue, steadyPrecipitationVolumeRateCubicMetersPerSecond, activeErosionClimateOut,
        stepClimateCache, durationSeconds);
    result.precipitatedWaterMassKilograms = totalPrecipitableWaterMass;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
