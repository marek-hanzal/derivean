#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

HydrologicClimateForcingResult evaluateHydrologicClimateForcing(planetColumns::PlanetColumns& columns,
                                                                std::span<const double> unloadedBedrockElevationMeters,
                                                                double durationSeconds, bool applyClimateWeatherCycle,
                                                                std::vector<double>& routedColumnWaterMassOut,
                                                                std::vector<std::uint8_t>& subBoilingMaskOut,
                                                                core::WorkQueue* workQueue,
                                                                HydrosphereErosionClimateContext* erosionClimateOut) {
    HydrologicClimateForcingResult result{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Evaluate molten/supercritical exclusion, subcritical Dalton phase equilibration, and local flash boiling.
    const detail::HydrologicBoilingEvaluation boiling =
        detail::evaluateHydrologicBoilingMask(columns, routedColumnWaterMassOut, subBoilingMaskOut, workQueue);
    result.drainedCondensateBufferMassKilograms = boiling.drainedBufferMassKilograms;
    result.boiledWaterMassKilograms = boiling.boiledWaterMassKilograms;
    result.boiledEntireInventoryToVapor = boiling.boiledEntireInventoryToVapor;
    if (boiling.boiledEntireInventoryToVapor || !boiling.hasSubBoilingSurface) {
        return result;
    }

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    if (!atmosphereActive && !(boiling.drainedBufferMassKilograms > 0.0) &&
        !(boiling.localFlashBoiledMassKilograms > 0.0)) {
        return result;
    }

    // 2. Physical Clausius-Clapeyron evaporation strictly from wet sub-boiling columns (0.0 on dry cells), coupled to
    //    local 2D surface wind speed when not in uniformInsolationControl.
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double referenceSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(referenceEvaporationTemperatureKelvin);
    const double baseAerodynamicWindFactor =
        detail::computeEvaporationAerodynamicWindFactor(columns.atmosphere.surfacePressurePascals);
    const auto surfaceWindField =
        atmosphereActive
            ? columnClimate::evaluateTwoDimensionalSurfaceWind(
                  columns, static_cast<double>(chronology::planetGenerationEnd.epochSeconds), workQueue, false)
            : columnClimate::TwoDimensionalSurfaceWindField{};

    std::vector<double> potentialEvaporationMetersPerSecond(cellCount, 0.0);
    std::vector<double> evaporativeFluxKilogramsPerSquareMeter(cellCount, 0.0);
    world::CompensatedSum totalEvaporatedMassSum{};
    world::CompensatedSum steadyWetEvaporationVolumeRateSum{};
    world::CompensatedSum weightedPotentialEvaporationSum{};
    world::CompensatedSum potentialEvaporationAreaSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMaskOut[cellIndex] == 0U) {
            continue;
        }
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double localAerodynamicWindFactor = detail::resolveColumnEvaporationAerodynamicFactor(
            baseAerodynamicWindFactor, surfaceWindField, cellIndex, columns.waterMassKilograms[cellIndex] > 0.0,
            columns.parameters.uniformInsolationControl);
        const double potentialRate = detail::evaluatePotentialEvaporationMetersPerSecond(
            columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceIceFraction[cellIndex],
            localAerodynamicWindFactor, referenceSaturationPressure);
        potentialEvaporationMetersPerSecond[cellIndex] = potentialRate;
        world::accumulate(weightedPotentialEvaporationSum, area * potentialRate);
        world::accumulate(potentialEvaporationAreaSum, area);
        if (!applyClimateWeatherCycle || !atmosphereActive || !(durationSeconds > 0.0)) {
            continue;
        }
        const double columnWaterMass = routedColumnWaterMassOut[cellIndex];
        if (!(columnWaterMass > 0.0)) {
            continue;
        }
        world::accumulate(steadyWetEvaporationVolumeRateSum, area * potentialRate);
        const double workingDepthMeters = columnWaterMass / (area * waterDensity);
        const double rawFraction = -std::expm1(-(potentialRate * durationSeconds) / workingDepthMeters);
        const double deepOceanCap =
            minimumDeepOceanTurnoverCapFraction + (1.0 - minimumDeepOceanTurnoverCapFraction) *
                                                      std::exp(-workingDepthMeters / deepOceanTurnoverScaleDepthMeters);
        const double evaporatedMass = columnWaterMass * std::min(rawFraction, deepOceanCap);
        if (evaporatedMass > 0.0) {
            routedColumnWaterMassOut[cellIndex] = std::max(0.0, columnWaterMass - evaporatedMass);
            evaporativeFluxKilogramsPerSquareMeter[cellIndex] = evaporatedMass / area;
            world::accumulate(totalEvaporatedMassSum, evaporatedMass);
        }
    }

    const double totalEvaporatedMass = world::combined(totalEvaporatedMassSum);
    result.evaporatedWaterMassKilograms = totalEvaporatedMass;
    const double globalCondensateMass = boiling.drainedBufferMassKilograms + boiling.localFlashBoiledMassKilograms;
    const double totalPrecipitableWaterMass = globalCondensateMass + totalEvaporatedMass;
    if (columns.parameters.enableAtmosphere && boiling.drainedBufferMassKilograms > 0.0) {
        columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    }
    if (!(totalPrecipitableWaterMass > 0.0)) {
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
        routedColumnWaterMassOut, workQueue, steadyPrecipitationVolumeRateCubicMetersPerSecond,
        activeErosionClimateOut);
    result.precipitatedWaterMassKilograms = totalPrecipitableWaterMass;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
