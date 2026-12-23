#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

[[nodiscard]] bool isColumnMoltenOrSupercritical(const planetColumns::PlanetColumns& columns,
                                                 std::size_t columnIndex) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return false;
    }
    return columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold ||
           columns.surfaceTemperatureKelvin[columnIndex] >= columnAtmosphere::waterCriticalPointTemperatureKelvin;
}

[[nodiscard]] double computeEffectiveLocalBoilingThresholdKelvin(const planetColumns::PlanetColumns& columns,
                                                                 double meanSurfaceTemperatureKelvin) noexcept {
    const double totalPressure = columns.atmosphere.surfacePressurePascals;
    if (!columns.parameters.enableAtmosphere || !(totalPressure > 0.0)) {
        return 0.0;
    }
    const double vaporPressure = std::clamp(columns.atmosphere.waterVaporPartialPressurePascals, 0.0, totalPressure);
    const double dryPressure = std::max(0.0, totalPressure - vaporPressure);
    const double vaporDominance = vaporPressure / totalPressure;
    const double clampedMeanTemperature =
        std::clamp(meanSurfaceTemperatureKelvin, 110.0, columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0);
    const double saturationAtMean =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(clampedMeanTemperature);
    const double columnFactor =
        columnAtmosphere::computeWaterVaporColumnCompressionFactor(dryPressure, saturationAtMean);
    const double relativeSaturationAtMean = vaporPressure / std::max(columnFactor * saturationAtMean, 1.0);
    // In a 1D vapor-dominated atmosphere already saturated at T_mean (e.g. pure-H2O ocean world), local vapor pressure
    // over warm equatorial oceans rises smoothly with insolation temperature rather than triggering spurious boiling.
    const double saturatedVaporDominance =
        vaporDominance * math::evaluateSmoothStep(0.85, 0.99, relativeSaturationAtMean);
    const double warmOceanTemperature = std::min(clampedMeanTemperature * vaporDominatedMeridionalWarmRatio,
                                                 columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0);
    const double effectiveBoilingPressure =
        dryPressure +
        std::max(vaporPressure, saturatedVaporDominance *
                                    columnAtmosphere::computeWaterSaturationVaporPressurePascals(warmOceanTemperature));
    const double boilingPoint = computeWaterBoilingPointKelvin(effectiveBoilingPressure);
    return boilingPoint > 0.0 ? (boilingPoint + localBoilingSuperheatMarginKelvin) : 0.0;
}

void vaporizeEntireInventoryIntoSuperheatedAtmosphere(planetColumns::PlanetColumns& columns,
                                                      double totalBoiledSpatialMassKilograms,
                                                      double drainedBufferMassKilograms,
                                                      double previousTotalIceMassKilograms,
                                                      core::WorkQueue* workQueue) {
    const double totalVaporizedMass = totalBoiledSpatialMassKilograms + drainedBufferMassKilograms;
    if (!(totalVaporizedMass > 0.0)) {
        return;
    }
    auto& atmosphere = columns.atmosphere;
    atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    atmosphere.atmosphericWaterVaporMassKilograms += totalVaporizedMass;

    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
    const double meanSurfaceTemperature = std::max(surfaceSummary.meanSurfaceTemperatureKelvin, 10.0);
    const double latentHeatJoulesPerKilogram =
        columnAtmosphere::computeWaterLatentHeatOfVaporizationJoulesPerKilogram(meanSurfaceTemperature);
    const double requiredVaporizationEnthalpyJoules =
        totalVaporizedMass * latentHeatJoulesPerKilogram +
        std::max(0.0, previousTotalIceMassKilograms) * waterLatentHeatOfFusionJoulesPerKilogram;
    if (requiredVaporizationEnthalpyJoules > 1.0) {
        const double transferredFromCrust =
            columnAtmosphere::transferGlobalCrustThermalEnergy(columns, -requiredVaporizationEnthalpyJoules, workQueue);
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= transferredFromCrust;
    }
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const auto refreshedSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
    columnAtmosphere::refreshDerivedAtmosphereState(atmosphere, gravity, refreshedSurface.totalSurfaceAreaSquareMeters,
                                                    refreshedSurface.meanSurfaceTemperatureKelvin,
                                                    refreshedSurface.meanBareBondAlbedo, 0.0);
}

struct BoilingClassificationScan {
    std::uint32_t subBoilingColumnCount = 0U;
    double totalSubBoilingAreaSquareMeters = 0.0;
    double totalBoiledMassKilograms = 0.0;
    bool allMoltenOrSupercritical = true;
};

[[nodiscard]] BoilingClassificationScan classifyBoilingColumns(const planetColumns::PlanetColumns& columns,
                                                               double boilingThresholdKelvin,
                                                               std::vector<double>& routedColumnWaterMassInOut,
                                                               std::vector<std::uint8_t>& subBoilingMaskOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    subBoilingMaskOut.assign(cellCount, 0U);
    BoilingClassificationScan scan{};
    world::CompensatedSum subBoilingAreaSum{};
    world::CompensatedSum boiledMassSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool moltenOrSupercritical = isColumnMoltenOrSupercritical(columns, cellIndex);
        scan.allMoltenOrSupercritical = scan.allMoltenOrSupercritical && moltenOrSupercritical;
        const bool locallySuperheated = columns.parameters.enableAtmosphere && boilingThresholdKelvin > 0.0 &&
                                        columns.surfaceTemperatureKelvin[cellIndex] > boilingThresholdKelvin;
        if (moltenOrSupercritical || locallySuperheated) {
            const double boiledMass = std::max(0.0, routedColumnWaterMassInOut[cellIndex]);
            if (boiledMass > 0.0) {
                world::accumulate(boiledMassSum, boiledMass);
                routedColumnWaterMassInOut[cellIndex] = 0.0;
            }
        } else {
            subBoilingMaskOut[cellIndex] = 1U;
            ++scan.subBoilingColumnCount;
            world::accumulate(subBoilingAreaSum, std::max(grid.cellAreasSquareMeters[cellIndex], 0.0));
        }
    }
    scan.totalSubBoilingAreaSquareMeters = world::combined(subBoilingAreaSum);
    scan.totalBoiledMassKilograms = world::combined(boiledMassSum);
    return scan;
}

} // namespace

HydrologicBoilingEvaluation evaluateHydrologicBoilingMask(planetColumns::PlanetColumns& columns,
                                                          std::vector<double>& routedColumnWaterMassOut,
                                                          std::vector<std::uint8_t>& subBoilingMaskOut,
                                                          core::WorkQueue* workQueue) {
    HydrologicBoilingEvaluation evaluation{};
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    routedColumnWaterMassOut.assign(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end());

    const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
    double boilingThresholdKelvin = computeEffectiveLocalBoilingThresholdKelvin(columns, meanSurfaceTemperature);
    double drainedBufferMass = columns.parameters.enableAtmosphere
                                   ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms)
                                   : 0.0;

    BoilingClassificationScan scan =
        classifyBoilingColumns(columns, boilingThresholdKelvin, routedColumnWaterMassOut, subBoilingMaskOut);
    double equilibratedVaporMass = 0.0;
    if (scan.subBoilingColumnCount == 0U || !(scan.totalSubBoilingAreaSquareMeters > 0.0)) {
        if (!columns.parameters.enableAtmosphere) {
            routedColumnWaterMassOut.assign(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end());
            subBoilingMaskOut.assign(cellCount, 1U);
            evaluation.totalSubBoilingAreaSquareMeters = grid.totalSurfaceAreaSquareMeters;
            evaluation.hasSubBoilingSurface = true;
            return evaluation;
        }
        if (scan.allMoltenOrSupercritical) {
            if (scan.totalBoiledMassKilograms > 0.0 || drainedBufferMass > 0.0) {
                const double previousTotalIceMass = sumSpatialSurfaceIceMassKilograms(columns, workQueue);
                std::fill(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end(), 0.0);
                std::fill(columns.surfaceIceMassKilograms.begin(), columns.surfaceIceMassKilograms.end(), 0.0);
                std::fill(columns.surfaceIceFraction.begin(), columns.surfaceIceFraction.end(), 0.0);
                routedColumnWaterMassOut.assign(cellCount, 0.0);
                vaporizeEntireInventoryIntoSuperheatedAtmosphere(columns, scan.totalBoiledMassKilograms,
                                                                 drainedBufferMass, previousTotalIceMass, workQueue);
                evaluation.boiledWaterMassKilograms = scan.totalBoiledMassKilograms;
                evaluation.drainedBufferMassKilograms = drainedBufferMass;
                evaluation.boiledEntireInventoryToVapor = true;
            }
            return evaluation;
        }
        // Subcritical solid planet superheated above ambient pressure: close via exact Dalton saturation equilibrium
        // so only the true vapor deficit boils off with exact crust latent cooling (zero supersaturation).
        equilibratedVaporMass = columnAtmosphere::closeSurfaceWaterVaporEquilibrium(columns, workQueue);
        drainedBufferMass = std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms);
        routedColumnWaterMassOut.assign(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end());
        const double remainingSpatialWater = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
        if (!(remainingSpatialWater > 0.0) && !(drainedBufferMass > 0.0)) {
            evaluation.boiledWaterMassKilograms = equilibratedVaporMass;
            evaluation.boiledEntireInventoryToVapor = true;
            return evaluation;
        }
        const double equilibratedMeanTemperature = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
        boilingThresholdKelvin = computeEffectiveLocalBoilingThresholdKelvin(columns, equilibratedMeanTemperature);
        scan = classifyBoilingColumns(columns, boilingThresholdKelvin, routedColumnWaterMassOut, subBoilingMaskOut);
        if (scan.subBoilingColumnCount == 0U || !(scan.totalSubBoilingAreaSquareMeters > 0.0)) {
            routedColumnWaterMassOut.assign(columns.waterMassKilograms.begin(), columns.waterMassKilograms.end());
            scan = classifyBoilingColumns(columns, 0.0, routedColumnWaterMassOut, subBoilingMaskOut);
        }
    }

    evaluation.drainedBufferMassKilograms = drainedBufferMass;
    evaluation.localFlashBoiledMassKilograms = scan.totalBoiledMassKilograms;
    evaluation.boiledWaterMassKilograms = equilibratedVaporMass + scan.totalBoiledMassKilograms;
    evaluation.totalSubBoilingAreaSquareMeters = scan.totalSubBoilingAreaSquareMeters;
    evaluation.hasSubBoilingSurface = scan.subBoilingColumnCount > 0U && scan.totalSubBoilingAreaSquareMeters > 0.0;
    return evaluation;
}

} // namespace derivean::simulation::columnHydrosphere::detail
