#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

[[nodiscard]] double evaluateZonalClimateBeltFactor(double absoluteLatitudeDegrees) noexcept {
    const double intertropicalOffset = absoluteLatitudeDegrees / 11.0;
    const double intertropicalConvergencePeak = 1.35 * std::exp(-0.5 * intertropicalOffset * intertropicalOffset);
    const double stormTrackOffset = (absoluteLatitudeDegrees - 52.0) / 11.0;
    const double stormTrackPeak = 1.05 * std::exp(-0.5 * stormTrackOffset * stormTrackOffset);
    const double subtropicalOffset = (absoluteLatitudeDegrees - 27.0) / 7.5;
    const double subtropicalDrying = 1.0 - 0.82 * std::exp(-0.5 * subtropicalOffset * subtropicalOffset);
    const double polarColdDrying = 0.20 + 0.80 * (1.0 - math::evaluateSmoothStep(65.0, 85.0, absoluteLatitudeDegrees));
    return (0.28 + intertropicalConvergencePeak + stormTrackPeak) * subtropicalDrying * polarColdDrying;
}

[[nodiscard]] double evaluateOrographicPrecipitationFactor(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                           std::span<const double> unloadedElevations,
                                                           std::size_t columnIndex,
                                                           double absoluteLatitudeDegrees) noexcept {
    const double tradeToWesterlyBlend = math::evaluateSmoothStep(25.0, 35.0, absoluteLatitudeDegrees);
    const double westerlyToPolarBlend = math::evaluateSmoothStep(60.0, 70.0, absoluteLatitudeDegrees);
    const double zonalEastWindSign = (-1.0 + 2.0 * tradeToWesterlyBlend) * (1.0 - 2.0 * westerlyToPolarBlend);

    const auto& centerDirection = grid.cellDirections[columnIndex];
    const auto& eastTangent = grid.cellEastTangents[columnIndex];
    const double selfElevation = unloadedElevations[columnIndex];
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    double eastGradientNumerator = 0.0;
    double eastGradientDenominator = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= grid.totalCellCount) {
            continue;
        }
        const core::Vector3Double chord = core::subtractVectors(grid.cellDirections[neighborIndex], centerDirection);
        const double eastOffsetMeters = core::computeDotProduct(chord, eastTangent) * planetRadiusMeters;
        eastGradientNumerator += (unloadedElevations[neighborIndex] - selfElevation) * eastOffsetMeters;
        eastGradientDenominator += eastOffsetMeters * eastOffsetMeters;
    }
    const double eastwardSlope =
        eastGradientDenominator > 1.0 ? (eastGradientNumerator / eastGradientDenominator) : 0.0;
    const double upwindSlope = zonalEastWindSign * eastwardSlope;
    return std::clamp(1.0 + 0.80 * std::tanh(upwindSlope / orographicSlopeReferenceGradient), 0.15, 1.85);
}

} // namespace

double computeEvaporationAerodynamicWindFactor(double surfacePressurePascals) noexcept {
    const double surfacePressure = std::max(0.0, surfacePressurePascals);
    return 0.25 + 0.75 * (surfacePressure / (surfacePressure + 0.1 * columnAtmosphere::standardAtmospherePascals));
}

double evaluatePotentialEvaporationMetersPerSecond(double surfaceTemperatureKelvin, double surfaceIceFraction,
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

double computeGrossPrecipitationWeights(const planetColumns::PlanetColumns& columns,
                                        std::span<const double> bedrockElevationMeters,
                                        std::span<const std::uint8_t> subBoilingMask,
                                        std::span<const double> evaporativeSourceField,
                                        bool hasSpatialEvaporativeSource, double globalCondensateFlux,
                                        std::vector<double>& grossPrecipitationWeightOut, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 1. Finite-length horizontal moisture transport (L_moist = 2,500 km; Trenberth 1998).
    std::vector<double> transportedMoisture(cellCount, 0.0);
    if (hasSpatialEvaporativeSource) {
        static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
            grid, atmosphericMoistureTransportLengthMeters, evaporativeSourceField, transportedMoisture, false,
            workQueue));
    }

    // 2. Hadley/Ferrel/Polar zonal convergence belts + zonal trade/westerly orographic uplift & rain shadow.
    grossPrecipitationWeightOut.assign(cellCount, 0.0);
    world::CompensatedSum grossWeightSum{};
    const bool uniformInsolation = columns.parameters.uniformInsolationControl;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] == 0U) {
            continue;
        }
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        const double moistureSupply = std::max(0.0, transportedMoisture[cellIndex]) + globalCondensateFlux;
        double climateEfficiency = 1.0;
        if (!uniformInsolation) {
            const double absoluteSineLatitude =
                std::clamp(std::abs(grid.cellDirections[cellIndex].coordinateY), 0.0, 1.0);
            const double absoluteLatitudeDegrees = std::asin(absoluteSineLatitude) * (180.0 / std::numbers::pi);
            const double zonalFactor = evaluateZonalClimateBeltFactor(absoluteLatitudeDegrees);
            const double orographicFactor =
                evaluateOrographicPrecipitationFactor(grid, bedrockElevationMeters, cellIndex, absoluteLatitudeDegrees);
            climateEfficiency = zonalFactor * orographicFactor;
        }
        const double weight = area * moistureSupply * climateEfficiency;
        grossPrecipitationWeightOut[cellIndex] = weight;
        world::accumulate(grossWeightSum, weight);
    }
    return world::combined(grossWeightSum);
}

void distributeAtmosphericPrecipitationMass(
    const planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    std::span<const std::uint8_t> subBoilingMask, std::span<const double> evaporativeFluxKilogramsPerSquareMeter,
    std::span<const double> potentialEvaporationMetersPerSecond, double meanPotentialEvaporationMetersPerSecond,
    double totalSubBoilingArea, double totalEvaporatedMassKilograms, double globalCondensateMassKilograms,
    double totalPrecipitableWaterMassKilograms, std::vector<double>& routedColumnWaterMassInOut,
    core::WorkQueue* workQueue, double steadyPrecipitationVolumeRateCubicMetersPerSecond,
    HydrosphereErosionClimateContext* erosionClimateOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double globalCondensateFlux = globalCondensateMassKilograms / std::max(totalSubBoilingArea, 1.0);

    std::vector<double> grossPrecipitationWeight;
    const double totalGrossWeight = computeGrossPrecipitationWeights(
        columns, unloadedBedrockElevationMeters, subBoilingMask, evaporativeFluxKilogramsPerSquareMeter,
        totalEvaporatedMassKilograms > 0.0, globalCondensateFlux, grossPrecipitationWeight, workQueue);
    if (erosionClimateOut != nullptr && steadyPrecipitationVolumeRateCubicMetersPerSecond > 0.0 &&
        totalSubBoilingArea > 0.0) {
        erosionClimateOut->subBoilingMask.assign(subBoilingMask.begin(), subBoilingMask.end());
        erosionClimateOut->potentialEvaporationMetersPerSecond.assign(potentialEvaporationMetersPerSecond.begin(),
                                                                      potentialEvaporationMetersPerSecond.end());
        erosionClimateOut->grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double share = totalGrossWeight > 0.0 ? (grossPrecipitationWeight[cellIndex] / totalGrossWeight)
                                                        : (area / totalSubBoilingArea);
            erosionClimateOut->grossPrecipitationMetersPerSecond[cellIndex] =
                (steadyPrecipitationVolumeRateCubicMetersPerSecond * share) / area;
        }
        erosionClimateOut->valid = true;
    }
    if (!(totalGrossWeight > 0.0)) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] != 0U) {
                const double share = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) / totalSubBoilingArea;
                routedColumnWaterMassInOut[cellIndex] += totalPrecipitableWaterMassKilograms * share;
            }
        }
        return;
    }

    // 3. Dimensionless Budyko (1974) aridity closure (P_gross - w * E_pot_scaled): subtropical descending belts and
    //    leeward rain shadows act as net evaporative sources (0.0 net rain), leaving arid sub-zero basins bone dry
    //    while conserving 100% of condensed water mass into humid surplus belts.
    const bool uniformInsolation = columns.parameters.uniformInsolationControl;
    const double meanPrecipitationFlux = totalPrecipitableWaterMassKilograms / totalSubBoilingArea;
    std::vector<double> netPrecipitationWeight(cellCount, 0.0);
    world::CompensatedSum netWeightSum{};
    if (!uniformInsolation && meanPotentialEvaporationMetersPerSecond > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double grossMass =
                totalPrecipitableWaterMassKilograms * (grossPrecipitationWeight[cellIndex] / totalGrossWeight);
            const double scaledEvaporativeDemandMass =
                area * meanPrecipitationFlux *
                (potentialEvaporationMetersPerSecond[cellIndex] / meanPotentialEvaporationMetersPerSecond);
            const double netContribution =
                std::max(0.0, grossMass - budykoAridityEvaporativeDemandWeight * scaledEvaporativeDemandMass);
            if (netContribution > 0.0) {
                netPrecipitationWeight[cellIndex] = netContribution;
                world::accumulate(netWeightSum, netContribution);
            }
        }
    }

    const double totalNetWeight = world::combined(netWeightSum);
    const bool useAridityFilteredWeights = totalNetWeight > 0.0;
    const double denominator = useAridityFilteredWeights ? totalNetWeight : totalGrossWeight;
    const auto& finalWeights = useAridityFilteredWeights ? netPrecipitationWeight : grossPrecipitationWeight;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (finalWeights[cellIndex] > 0.0) {
            routedColumnWaterMassInOut[cellIndex] +=
                totalPrecipitableWaterMassKilograms * (finalWeights[cellIndex] / denominator);
        }
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
