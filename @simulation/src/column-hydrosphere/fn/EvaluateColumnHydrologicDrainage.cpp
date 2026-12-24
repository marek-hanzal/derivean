#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "column-hydrosphere/fn/RouteSteadyStateCatchmentDrainage.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

void resizeDrainageSnapshot(ColumnHydrologicDrainageSnapshot& snapshot, std::uint32_t cellCount) {
    snapshot.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.netRunoffSurplusMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.budykoAridityIndex.assign(cellCount, 0.0f);
    snapshot.catchmentAreaSquareMeters.assign(cellCount, 0.0f);
    snapshot.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.downhillFlowEast.assign(cellCount, 0.0f);
    snapshot.downhillFlowNorth.assign(cellCount, 0.0f);
    snapshot.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    snapshot.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    snapshot.equilibriumGlacierFraction.assign(cellCount, 0.0f);
}

void evaluateTerrestrialCryosphereEquilibrium(double surfaceTemperatureKelvin, double grossPrecipitationMetersPerSecond,
                                              double potentialEvaporationMetersPerSecond,
                                              float& equilibriumSnowIceFractionOut,
                                              float& equilibriumGlacierFractionOut) noexcept {
    if (!(grossPrecipitationMetersPerSecond > 0.0) ||
        surfaceTemperatureKelvin >= cryosphereSnowfallTransitionUpperKelvin) {
        equilibriumSnowIceFractionOut = 0.0f;
        equilibriumGlacierFractionOut = 0.0f;
        return;
    }
    const double snowfallFraction =
        1.0 - math::evaluateSmoothStep(cryosphereSnowfallTransitionLowerKelvin, cryosphereSnowfallTransitionUpperKelvin,
                                       surfaceTemperatureKelvin);
    const double snowfallRate = grossPrecipitationMetersPerSecond * snowfallFraction;
    if (!(snowfallRate > 0.0)) {
        equilibriumSnowIceFractionOut = 0.0f;
        equilibriumGlacierFractionOut = 0.0f;
        return;
    }

    // Annual radiative/degree-day ablation (Hock 2003) + Clausius-Clapeyron sublimation + wind-scour floor.
    const double meltExcessKelvin = std::max(0.0, surfaceTemperatureKelvin - cryosphereAnnualMeltOnsetKelvin);
    const double meltRate = cryosphereDegreeDayMeltRateMetersPerSecondKelvin * meltExcessKelvin *
                            math::evaluateSmoothStep(cryosphereAnnualMeltRampLowerKelvin,
                                                     cryosphereAnnualMeltRampUpperKelvin, surfaceTemperatureKelvin);
    const double totalAblationRate = std::max(0.0, potentialEvaporationMetersPerSecond) + meltRate +
                                     cryosphereMechanicalAblationFloorMetersPerSecond;
    const double massBalanceRatio = snowfallRate / totalAblationRate;

    const double warmSnowCutoff =
        1.0 - math::evaluateSmoothStep(seaIceFreezingOnsetTemperatureKelvin, cryosphereSnowfallTransitionUpperKelvin,
                                       surfaceTemperatureKelvin);
    const double snowFraction = std::clamp((massBalanceRatio / (massBalanceRatio + 0.50)) * warmSnowCutoff, 0.0, 1.0);
    const double coldGlacierFactor =
        1.0 - math::evaluateSmoothStep(cryosphereGlacierFullCoverTemperatureKelvin,
                                       seaIceFreezingOnsetTemperatureKelvin, surfaceTemperatureKelvin);
    const double firnSupplyFactor = snowfallRate / (snowfallRate + cryosphereFirnSupplyScaleMetersPerSecond);
    const double rawGlacierFraction =
        math::evaluateSmoothStep(0.80, 3.50, massBalanceRatio) * coldGlacierFactor * firnSupplyFactor;
    const double glacierFraction = std::clamp(std::min(rawGlacierFraction, snowFraction), 0.0, 1.0);

    equilibriumSnowIceFractionOut = static_cast<float>(snowFraction);
    equilibriumGlacierFractionOut = static_cast<float>(glacierFraction);
}

} // namespace

double evaluateBudykoEvaporativeIndex(double aridityIndex) noexcept {
    if (std::isinf(aridityIndex) && aridityIndex > 0.0) {
        return 1.0;
    }
    if (!std::isfinite(aridityIndex) || !(aridityIndex > 0.0)) {
        return 0.0;
    }
    const double hyperbolicTangentTerm = aridityIndex < 1.0e-4 ? 1.0 : std::tanh(1.0 / aridityIndex);
    const double waterAvailabilityTerm = -std::expm1(-aridityIndex);
    const double product = aridityIndex * hyperbolicTangentTerm * waterAvailabilityTerm;
    return std::clamp(std::sqrt(std::max(product, 0.0)), 0.0, 1.0);
}

ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(const planetColumns::PlanetColumns& columns,
                                                                  core::WorkQueue* workQueue) {
    ColumnHydrologicDrainageSnapshot snapshot{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return snapshot;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    resizeDrainageSnapshot(snapshot, cellCount);

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double totalSpatialWaterMass = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
    const double condensedBufferMass =
        atmosphereActive ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) : 0.0;
    const double atmosphericVaporMass =
        atmosphereActive ? std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms) : 0.0;
    const bool hasWaterInventory =
        (totalSpatialWaterMass > 0.0) || (condensedBufferMass > 0.0) || (atmosphericVaporMass > 0.0);

    std::vector<std::uint8_t> subBoilingMask(cellCount, 0U);
    std::vector<double> potentialEvaporation(cellCount, 0.0);
    std::vector<double> grossPrecipitation(cellCount, 0.0);
    std::vector<double> netRunoffSurplus(cellCount, 0.0);
    std::vector<double> aridityIndex(cellCount, 0.0);

    bool hasActiveHydrology = false;
    if (atmosphereActive) {
        const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, referenceEvaporationTemperatureKelvin,
            workQueue);
        const double boilingThresholdKelvin =
            detail::computeEffectiveLocalBoilingThresholdKelvin(columns, meanSurfaceTemperature);

        const double referenceSaturationPressure =
            columnAtmosphere::computeWaterSaturationVaporPressurePascals(referenceEvaporationTemperatureKelvin);
        const double aerodynamicWindFactor =
            detail::computeEvaporationAerodynamicWindFactor(columns.atmosphere.surfacePressurePascals);

        std::vector<double> wetEvaporationFlux(cellCount, 0.0);
        world::CompensatedSum subBoilingAreaSum{};
        world::CompensatedSum wetEvaporationVolumeRateSum{};
        world::CompensatedSum potentialEvaporationWeightedSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool moltenOrSupercritical = detail::isColumnMoltenOrSupercritical(columns, cellIndex);
            const bool locallySuperheated =
                boilingThresholdKelvin > 0.0 && columns.surfaceTemperatureKelvin[cellIndex] > boilingThresholdKelvin;
            if (moltenOrSupercritical || locallySuperheated) {
                continue;
            }
            subBoilingMask[cellIndex] = 1U;
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
            const double seaIceCover = cellIndex < columns.surfaceIceFraction.size()
                                           ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                           : 0.0;
            const double potentialRate = detail::evaluatePotentialEvaporationMetersPerSecond(
                columns.surfaceTemperatureKelvin[cellIndex], seaIceCover, aerodynamicWindFactor,
                referenceSaturationPressure);
            potentialEvaporation[cellIndex] = potentialRate;
            world::accumulate(subBoilingAreaSum, area);
            world::accumulate(potentialEvaporationWeightedSum, area * potentialRate);
            if (columns.waterMassKilograms[cellIndex] > 0.0) {
                wetEvaporationFlux[cellIndex] = potentialRate;
                world::accumulate(wetEvaporationVolumeRateSum, area * potentialRate);
            }
        }

        const double totalSubBoilingArea = world::combined(subBoilingAreaSum);
        const double totalWetEvaporationVolumeRate = world::combined(wetEvaporationVolumeRateSum);
        const double meanPotentialRate =
            totalSubBoilingArea > 0.0 ? (world::combined(potentialEvaporationWeightedSum) / totalSubBoilingArea) : 0.0;

        if (hasWaterInventory && totalSubBoilingArea > 0.0) {
            constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            double globalVaporSupplyFlux = 0.0;
            if (!(totalWetEvaporationVolumeRate > 0.0)) {
                const double atmosphericWaterDepthMeters =
                    (atmosphericVaporMass + condensedBufferMass) / (totalSubBoilingArea * waterDensity);
                globalVaporSupplyFlux =
                    std::min(atmosphericWaterDepthMeters / atmosphericMoistureResidenceTimeSeconds, meanPotentialRate);
            }
            const double totalSteadyVolumeRate =
                totalWetEvaporationVolumeRate + totalSubBoilingArea * globalVaporSupplyFlux;
            if (totalSteadyVolumeRate > 0.0) {
                hasActiveHydrology = true;
                std::vector<double> grossWeights;
                const double totalGrossWeight = detail::computeGrossPrecipitationWeights(
                    columns, columns.elevationMeters, subBoilingMask, wetEvaporationFlux,
                    totalWetEvaporationVolumeRate > 0.0, globalVaporSupplyFlux, grossWeights, workQueue);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    if (subBoilingMask[cellIndex] == 0U) {
                        continue;
                    }
                    const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double share = totalGrossWeight > 0.0 ? (grossWeights[cellIndex] / totalGrossWeight)
                                                                : (area / totalSubBoilingArea);
                    grossPrecipitation[cellIndex] = (totalSteadyVolumeRate * share) / area;
                }
            }
        }

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double potentialRate = potentialEvaporation[cellIndex];
            const double grossRate = grossPrecipitation[cellIndex];
            const double localAridity =
                std::clamp(potentialRate / std::max(grossRate, budykoAridityDenominatorFloorMetersPerSecond), 0.0,
                           maximumBudykoAridityIndex);
            aridityIndex[cellIndex] = localAridity;
            const double evaporativeRatio = evaluateBudykoEvaporativeIndex(localAridity);
            const double localNetRunoff =
                hasActiveHydrology ? std::max(0.0, grossRate * (1.0 - evaporativeRatio)) : 0.0;
            netRunoffSurplus[cellIndex] = localNetRunoff;

            snapshot.potentialEvaporationMetersPerSecond[cellIndex] = static_cast<float>(potentialRate);
            snapshot.grossPrecipitationMetersPerSecond[cellIndex] = static_cast<float>(grossRate);
            snapshot.netRunoffSurplusMetersPerSecond[cellIndex] = static_cast<float>(localNetRunoff);
            snapshot.budykoAridityIndex[cellIndex] = static_cast<float>(localAridity);

            const bool subaerialSolidLand =
                !(columns.waterMassKilograms[cellIndex] > 0.0) &&
                columns.surfaceLiquidFraction[cellIndex] <= planetColumns::crustMeltPercolationThreshold;
            if (hasActiveHydrology && subaerialSolidLand) {
                evaluateTerrestrialCryosphereEquilibrium(columns.surfaceTemperatureKelvin[cellIndex], grossRate,
                                                         potentialRate, snapshot.equilibriumSnowIceFraction[cellIndex],
                                                         snapshot.equilibriumGlacierFraction[cellIndex]);
            }
        }
    }

    detail::routeSteadyStateCatchmentDrainage(columns, subBoilingMask, grossPrecipitation, potentialEvaporation,
                                              netRunoffSurplus, aridityIndex, hasActiveHydrology, snapshot);
    return snapshot;
}

} // namespace derivean::simulation::columnHydrosphere
