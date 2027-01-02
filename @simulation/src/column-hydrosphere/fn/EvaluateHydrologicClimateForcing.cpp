#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/DistributeCachedCondensateWeights.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicEvaporationBatch.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

HydrologicClimateForcingResult evaluateHydrologicClimateForcing(
    planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    double elapsedSeconds, double durationSeconds, bool applyClimateWeatherCycle,
    std::vector<double>& routedColumnWaterMassOut, std::vector<std::uint8_t>& subBoilingMaskOut,
    core::WorkQueue* workQueue, HydrosphereErosionClimateContext* erosionClimateOut,
    columnClimate::TwoDimensionalSurfaceWindField* surfaceWindFieldOut,
    columnClimate::StepClimateTransferCache* stepClimateCache, std::span<double> routingBedrockElevationsInOut,
    bool applyCoupledWaterLoadIsostasy,
    const columnClimate::TwoDimensionalSurfaceWindField** activeSurfaceWindFieldOut) {
    HydrologicClimateForcingResult result{};
    if (activeSurfaceWindFieldOut != nullptr) {
        *activeSurfaceWindFieldOut = nullptr;
    }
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
        if (detail::tryDistributeCondensateWithCachedWeights(cellCount, subBoilingMaskOut, *stepClimateCache,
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
    thread_local scratchMemory::ManagedThreadLocalScratch<columnClimate::TwoDimensionalSurfaceWindField>
        fallbackSurfaceWindFieldScratch{};
    const columnClimate::TwoDimensionalSurfaceWindField* activeWindPointer = nullptr;
    bool windOwnedByStepClimateCache = false;
    auto& fallbackWindField =
        surfaceWindFieldOut != nullptr ? *surfaceWindFieldOut : fallbackSurfaceWindFieldScratch.get();
    if (atmosphereActive) {
        const double meanSurfaceTemperatureKelvin =
            std::max(planetColumns::computeSolidAngleWeightedMean(columns.grid->cellSolidAnglesSteradians,
                                                                  columns.surfaceTemperatureKelvin, 288.0, workQueue),
                     10.0);
        const auto windOceanSignature =
            columnClimate::computeActiveOceanMaskSignature(columns, meanSurfaceTemperatureKelvin);
        const bool reuseCachedWind = columnClimate::canReuseCachedSurfaceWind(
            stepClimateCache, columns, windOceanSignature, meanSurfaceTemperatureKelvin,
            columns.atmosphere.surfacePressurePascals);
        if (reuseCachedWind && activeSurfaceWindFieldOut != nullptr) {
            activeWindPointer = &stepClimateCache->surfaceWindField;
            windOwnedByStepClimateCache = true;
        } else if (reuseCachedWind) {
            fallbackWindField = stepClimateCache->surfaceWindField;
            activeWindPointer = &fallbackWindField;
        } else {
            const bool writeDirectlyToCache = computeStreamfunctionForStepCache && activeSurfaceWindFieldOut != nullptr;
            auto& destinationWind = writeDirectlyToCache ? stepClimateCache->surfaceWindField : fallbackWindField;
            columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, destinationWind, elapsedSeconds, workQueue,
                                                                 computeStreamfunctionForStepCache);
            if (computeStreamfunctionForStepCache && destinationWind.windSpeedTenMetersPerSecond.size() == cellCount) {
                const auto recordedOceanSignature = columnClimate::computeActiveOceanMaskSignature(
                    columns, destinationWind.meanSurfaceTemperatureKelvin);
                if (writeDirectlyToCache) {
                    columnClimate::recordCachedSurfaceWindMetadata(*stepClimateCache, columns, recordedOceanSignature,
                                                                   destinationWind.meanSurfaceTemperatureKelvin,
                                                                   columns.atmosphere.surfacePressurePascals);
                } else {
                    columnClimate::recordCachedSurfaceWind(
                        *stepClimateCache, columns, destinationWind, recordedOceanSignature,
                        destinationWind.meanSurfaceTemperatureKelvin, columns.atmosphere.surfacePressurePascals);
                }
            }
            activeWindPointer = &destinationWind;
            windOwnedByStepClimateCache = writeDirectlyToCache;
        }
    } else {
        columnClimate::clearTwoDimensionalSurfaceWindField(fallbackWindField);
        activeWindPointer = &fallbackWindField;
    }
    const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField = *activeWindPointer;
    if (activeSurfaceWindFieldOut != nullptr) {
        *activeSurfaceWindFieldOut = activeWindPointer;
    }

    scratchMemory::ScopedPooledVector<double> potentialEvaporationScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> evaporativeFluxScratch(cellCount);
    auto& potentialEvaporationMetersPerSecond = potentialEvaporationScratch.get();
    auto& evaporativeFluxKilogramsPerSquareMeter = evaporativeFluxScratch.get();
    potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
    evaporativeFluxKilogramsPerSquareMeter.assign(cellCount, 0.0);
    double* potentialEvaporationData = potentialEvaporationMetersPerSecond.data();
    double* evaporativeFluxData = evaporativeFluxKilogramsPerSquareMeter.data();

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<detail::EvaporationChunkTotals> chunkTotalsBuffer(chunkCount);
    detail::EvaporationChunkTotals* chunkTotals = chunkTotalsBuffer.data();
    const bool extractEvaporation = applyClimateWeatherCycle && atmosphereActive && (durationSeconds > 0.0);
    const bool uniformInsolation = columns.parameters.uniformInsolationControl;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            detail::evaluateHydrologicEvaporationRangeTiled(
                columns, surfaceWindField, subBoilingMaskOut, baseAerodynamicWindFactor, referenceSaturationPressure,
                durationSeconds, extractEvaporation, uniformInsolation, beginIndex, endIndex, routedColumnWaterMassOut,
                potentialEvaporationData, evaporativeFluxData, chunkTotals[chunkIndex]);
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
            if (windOwnedByStepClimateCache) {
                erosionClimateOut->activeSurfaceWindField = &surfaceWindField;
            } else {
                erosionClimateOut->activeSurfaceWindField = nullptr;
                erosionClimateOut->surfaceWindField = surfaceWindField;
            }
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
        stepClimateCache, durationSeconds, windOwnedByStepClimateCache);
    result.precipitatedWaterMassKilograms = totalPrecipitableWaterMass;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
