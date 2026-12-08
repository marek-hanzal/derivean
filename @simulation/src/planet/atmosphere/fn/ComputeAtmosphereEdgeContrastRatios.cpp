#include "planet/atmosphere/fn/ComputeAtmosphereEdgeContrastRatios.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::planet {

namespace {

void updateMinimumPositiveRatio(double firstValue, double secondValue, double& minimumRatioInOut) noexcept {
    const double maximumValue = std::max(firstValue, secondValue);
    if (maximumValue > 0.0) {
        minimumRatioInOut = std::min(
            minimumRatioInOut, std::clamp(std::min(firstValue, secondValue) / maximumValue, 0.0, 1.0)
        );
    }
}

double computePairwiseInterfaceGeopotentialJump(
    const AtmosphereContrastColumn& firstColumn,
    const AtmosphereContrastColumn& secondColumn,
    double surfaceGeopotentialDifference,
    double edgeLowerTemperatureKelvin,
    double specificGasConstantJoulesPerKilogramKelvin
) noexcept {
    if (firstColumn.upperMassKilogramsPerSquareMeter <= 1.0e-12 ||
        secondColumn.upperMassKilogramsPerSquareMeter <= 1.0e-12) {
        return surfaceGeopotentialDifference;
    }
    const double firstRatio =
        firstColumn.lowerMassKilogramsPerSquareMeter / firstColumn.upperMassKilogramsPerSquareMeter;
    const double secondRatio =
        secondColumn.lowerMassKilogramsPerSquareMeter / secondColumn.upperMassKilogramsPerSquareMeter;
    const double ratioDifference = secondRatio - firstRatio;
    const double onePlusFirst = 1.0 + firstRatio;
    const double onePlusSecond = 1.0 + secondRatio;
    const double logRatioDifference = (std::abs(ratioDifference) <= 0.5 * onePlusFirst)
        ? std::log1p(ratioDifference / onePlusFirst)
        : std::log(onePlusSecond / onePlusFirst);
    const double meanLogThickness = 0.5 * (std::log1p(firstRatio) + std::log1p(secondRatio));
    const double lowerTemperatureDifference =
        (firstColumn.lowerMassKilogramsPerSquareMeter > 0.0 && secondColumn.lowerMassKilogramsPerSquareMeter > 0.0)
            ? (secondColumn.lowerTemperatureKelvin - firstColumn.lowerTemperatureKelvin)
            : 0.0;
    return surfaceGeopotentialDifference +
           specificGasConstantJoulesPerKilogramKelvin *
               (edgeLowerTemperatureKelvin * logRatioDifference + lowerTemperatureDifference * meanLogThickness);
}

} // namespace

double computeAtmosphereHydrostaticDecayWeight(
    double positiveGeopotentialJumpJoulesPerKilogram,
    double specificGasConstantJoulesPerKilogramKelvin,
    double scaleTemperatureKelvin
) noexcept {
    if (positiveGeopotentialJumpJoulesPerKilogram <= 0.0 ||
        specificGasConstantJoulesPerKilogramKelvin <= 0.0 ||
        scaleTemperatureKelvin <= 0.0) {
        return 1.0;
    }
    return std::exp(-std::clamp(
        positiveGeopotentialJumpJoulesPerKilogram /
            (specificGasConstantJoulesPerKilogramKelvin * scaleTemperatureKelvin),
        0.0,
        60.0
    ));
}

AtmosphereEdgeContrastRatios computeAtmosphereEdgeHydrostaticContrastRatios(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<AtmosphereContrastColumn>& columns,
    double specificGasConstantJoulesPerKilogramKelvin,
    double minimumAtmosphereTemperatureKelvin
) noexcept {
    AtmosphereEdgeContrastRatios ratios{};
    const std::size_t cellCount = columns.size();
    for (const auto& edge : grid.edges) {
        if (edge.firstCellIndex >= cellCount || edge.secondCellIndex >= cellCount) {
            continue;
        }
        const auto& first = columns[edge.firstCellIndex];
        const auto& second = columns[edge.secondCellIndex];
        if (first.totalMassKilogramsPerSquareMeter <= 0.0 && second.totalMassKilogramsPerSquareMeter <= 0.0) {
            continue;
        }

        const double surfaceGeopotentialDifference =
            second.surfaceGeopotentialJoulesPerKilogram - first.surfaceGeopotentialJoulesPerKilogram;
        const double rawEdgeLowerTemperature =
            (first.lowerMassKilogramsPerSquareMeter > 0.0 && second.lowerMassKilogramsPerSquareMeter > 0.0)
                ? (0.5 * (first.lowerTemperatureKelvin + second.lowerTemperatureKelvin))
                : ((first.lowerMassKilogramsPerSquareMeter > 0.0) ? first.lowerTemperatureKelvin
                                                                  : second.lowerTemperatureKelvin);
        const double edgeLowerTemperature = std::max(rawEdgeLowerTemperature, minimumAtmosphereTemperatureKelvin);
        const double firstLowerWeight = computeAtmosphereHydrostaticDecayWeight(
            surfaceGeopotentialDifference, specificGasConstantJoulesPerKilogramKelvin, edgeLowerTemperature
        );
        const double secondLowerWeight = computeAtmosphereHydrostaticDecayWeight(
            -surfaceGeopotentialDifference, specificGasConstantJoulesPerKilogramKelvin, edgeLowerTemperature
        );
        const double firstTotalReconstructed = first.totalMassKilogramsPerSquareMeter * firstLowerWeight;
        const double secondTotalReconstructed = second.totalMassKilogramsPerSquareMeter * secondLowerWeight;

        const double interfaceGeopotentialDifference = computePairwiseInterfaceGeopotentialJump(
            first, second, surfaceGeopotentialDifference, rawEdgeLowerTemperature,
            specificGasConstantJoulesPerKilogramKelvin
        );
        const double rawEdgeUpperTemperature =
            (first.upperMassKilogramsPerSquareMeter > 0.0 && second.upperMassKilogramsPerSquareMeter > 0.0)
                ? (0.5 * (first.upperTemperatureKelvin + second.upperTemperatureKelvin))
                : ((first.upperMassKilogramsPerSquareMeter > 0.0) ? first.upperTemperatureKelvin
                                                                  : second.upperTemperatureKelvin);
        const double edgeUpperTemperature = std::max(rawEdgeUpperTemperature, minimumAtmosphereTemperatureKelvin);
        const double firstUpperWeight = computeAtmosphereHydrostaticDecayWeight(
            interfaceGeopotentialDifference, specificGasConstantJoulesPerKilogramKelvin, edgeUpperTemperature
        );
        const double secondUpperWeight = computeAtmosphereHydrostaticDecayWeight(
            -interfaceGeopotentialDifference, specificGasConstantJoulesPerKilogramKelvin, edgeUpperTemperature
        );
        const double firstUpperReconstructed = first.upperMassKilogramsPerSquareMeter * firstUpperWeight;
        const double secondUpperReconstructed = second.upperMassKilogramsPerSquareMeter * secondUpperWeight;
        const double firstLowerReconstructed = (first.lowerMassKilogramsPerSquareMeter > 0.0)
            ? std::min(
                  first.lowerMassKilogramsPerSquareMeter * firstLowerWeight,
                  std::max(0.0, firstTotalReconstructed - firstUpperReconstructed)
              )
            : 0.0;
        const double secondLowerReconstructed = (second.lowerMassKilogramsPerSquareMeter > 0.0)
            ? std::min(
                  second.lowerMassKilogramsPerSquareMeter * secondLowerWeight,
                  std::max(0.0, secondTotalReconstructed - secondUpperReconstructed)
              )
            : 0.0;

        updateMinimumPositiveRatio(
            firstTotalReconstructed * first.columnTemperatureKelvin,
            secondTotalReconstructed * second.columnTemperatureKelvin,
            ratios.minimumTotalPressureRatio
        );
        updateMinimumPositiveRatio(
            firstLowerReconstructed * first.lowerTemperatureKelvin,
            secondLowerReconstructed * second.lowerTemperatureKelvin,
            ratios.minimumLowerPressureRatio
        );
        updateMinimumPositiveRatio(
            firstUpperReconstructed * first.upperTemperatureKelvin,
            secondUpperReconstructed * second.upperTemperatureKelvin,
            ratios.minimumUpperPressureRatio
        );
    }
    return ratios;
}

} // namespace derivean::simulation::planet
