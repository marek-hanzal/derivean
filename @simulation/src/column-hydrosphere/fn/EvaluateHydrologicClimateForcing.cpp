#include "column-hydrosphere/fn/EvaluateHydrologicClimateForcing.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

[[nodiscard]] double evaluatePotentialEvaporationMetersPerSecond(double surfaceTemperatureKelvin,
                                                                 double surfaceIceFraction,
                                                                 double aerodynamicWindFactor,
                                                                 double referenceSaturationPressurePascals) noexcept {
    const double clampedTemperature =
        std::clamp(surfaceTemperatureKelvin, 110.0, columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0e-3);
    const double saturationPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(clampedTemperature);
    const double rawSaturationRatio = saturationPressure / std::max(referenceSaturationPressurePascals, 1.0);
    const double boundedSaturationRatio =
        rawSaturationRatio / (1.0 + rawSaturationRatio / maximumEvaporationSaturationMultiplier);
    const double temperaturePhaseFactor =
        frozenSublimationRateRatio +
        (1.0 - frozenSublimationRateRatio) * math::evaluateSmoothStep(sublimationPhaseTransitionLowerKelvin,
                                                                      sublimationPhaseTransitionUpperKelvin,
                                                                      clampedTemperature);
    const double seaIceCoverFactor =
        1.0 - std::clamp(surfaceIceFraction, 0.0, 1.0) * (1.0 - frozenSublimationRateRatio);
    return referenceEarthEvaporationMetersPerSecond * boundedSaturationRatio *
           std::min(temperaturePhaseFactor, seaIceCoverFactor) * aerodynamicWindFactor;
}

} // namespace

HydrologicClimateForcingResult evaluateHydrologicClimateForcing(planetColumns::PlanetColumns& columns,
                                                                std::span<const double> unloadedBedrockElevationMeters,
                                                                double durationSeconds, bool applyClimateWeatherCycle,
                                                                std::vector<double>& routedColumnWaterMassOut,
                                                                std::vector<std::uint8_t>& subBoilingMaskOut,
                                                                core::WorkQueue* workQueue) {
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

    // 2. Physical Clausius-Clapeyron evaporation strictly from wet sub-boiling columns (0.0 on dry cells).
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double referenceSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(referenceEvaporationTemperatureKelvin);
    const double surfacePressure = std::max(0.0, columns.atmosphere.surfacePressurePascals);
    const double aerodynamicWindFactor =
        0.25 + 0.75 * (surfacePressure / (surfacePressure + 0.1 * columnAtmosphere::standardAtmospherePascals));

    std::vector<double> potentialEvaporationMetersPerSecond(cellCount, 0.0);
    std::vector<double> evaporativeFluxKilogramsPerSquareMeter(cellCount, 0.0);
    world::CompensatedSum totalEvaporatedMassSum{};
    world::CompensatedSum weightedPotentialEvaporationSum{};
    world::CompensatedSum potentialEvaporationAreaSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMaskOut[cellIndex] == 0U) {
            continue;
        }
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double potentialRate = evaluatePotentialEvaporationMetersPerSecond(
            columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceIceFraction[cellIndex], aerodynamicWindFactor,
            referenceSaturationPressure);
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
    detail::distributeAtmosphericPrecipitationMass(
        columns, unloadedBedrockElevationMeters, subBoilingMaskOut, evaporativeFluxKilogramsPerSquareMeter,
        potentialEvaporationMetersPerSecond, meanPotentialRate, boiling.totalSubBoilingAreaSquareMeters,
        totalEvaporatedMass, globalCondensateMass, totalPrecipitableWaterMass, routedColumnWaterMassOut, workQueue);
    result.precipitatedWaterMassKilograms = totalPrecipitableWaterMass;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
