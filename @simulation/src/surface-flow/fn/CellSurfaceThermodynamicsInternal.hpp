// Internal O(1) three-segment piecewise-linear enthalpy depressed-quartic fast path for CellSurfaceThermodynamics.
#pragma once

#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "thermodynamics/fn/DepressedQuarticSolver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::surfaceFlow::detail {

// Classifies the strictly increasing cell thermal balance onto its unique piecewise-linear enthalpy segment in O(1)
// (zero extra u(T) branching) and solves R * T^4 + G_segment * T = B_segment via 1 consteval Chebyshev Estrin seed +
// 1 exact FMA Newton correction. Falls back cleanly to bracketed Newton if the root ever exits its segment.
[[nodiscard]] inline bool trySolveCellDepressedQuarticSegmentKelvin(
    const SurfaceFlowCellState& cell, double thermalMassKilograms, double radiationCoefficient,
    double conductanceCoefficient, double constantSourceEnergy, double initialGuessKelvin, double lowerTemperatureFloor,
    double& temperatureKelvinOut) noexcept {
    if (!(thermalMassKilograms >= 0.0) || !(cell.liquidusTemperatureKelvin > cell.solidusTemperatureKelvin)) {
        return false;
    }
    const double baseHeatCapacity = std::max(cell.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const double latentHeat = std::max(0.0, cell.latentHeatOfFusionJoulesPerKilogram);
    const double solidusTemperature = cell.solidusTemperatureKelvin;
    const double liquidusTemperature = cell.liquidusTemperatureKelvin;
    const double linearSolidConductance = conductanceCoefficient + thermalMassKilograms * baseHeatCapacity;

    double segmentLinearConductance = linearSolidConductance;
    double segmentRightHandSide = constantSourceEnergy;
    double segmentLowerBound = lowerTemperatureFloor;
    double segmentUpperBound = std::numeric_limits<double>::infinity();

    const auto evaluateSimpleQuarticResidual = [&](double temperature, double linearConductance,
                                                   double rightHandSide) noexcept {
        const double squared = temperature * temperature;
        return std::fma(radiationCoefficient * squared, squared,
                        std::fma(linearConductance, temperature, -rightHandSide));
    };

    if (solidusTemperature >= lowerTemperatureFloor &&
        evaluateSimpleQuarticResidual(solidusTemperature, linearSolidConductance, constantSourceEnergy) >= 0.0) {
        segmentUpperBound = solidusTemperature;
    } else if (liquidusTemperature >= lowerTemperatureFloor &&
               evaluateSimpleQuarticResidual(liquidusTemperature, linearSolidConductance,
                                             constantSourceEnergy - thermalMassKilograms * latentHeat) >= 0.0) {
        const double meltingBandKelvin = liquidusTemperature - solidusTemperature;
        segmentLinearConductance = linearSolidConductance + thermalMassKilograms * (latentHeat / meltingBandKelvin);
        segmentRightHandSide =
            constantSourceEnergy + thermalMassKilograms * latentHeat * (solidusTemperature / meltingBandKelvin);
        segmentLowerBound = std::max(lowerTemperatureFloor, solidusTemperature);
        segmentUpperBound = liquidusTemperature;
    } else {
        segmentRightHandSide = constantSourceEnergy - thermalMassKilograms * latentHeat;
        segmentLowerBound = std::max(lowerTemperatureFloor, liquidusTemperature);
    }

    if (!(segmentRightHandSide > 0.0)) {
        return false;
    }
    double directTemperature = 0.0;
    if (radiationCoefficient > 0.0) {
        const double segmentGuess = (initialGuessKelvin >= segmentLowerBound && initialGuessKelvin <= segmentUpperBound)
                                        ? initialGuessKelvin
                                        : 0.0;
        directTemperature = thermodynamics::solveDepressedQuarticPositiveRoot(
            radiationCoefficient, segmentLinearConductance, segmentRightHandSide, lowerTemperatureFloor, segmentGuess);
    } else if (segmentLinearConductance > 0.0) {
        directTemperature = std::max(lowerTemperatureFloor, segmentRightHandSide / segmentLinearConductance);
    } else {
        return false;
    }
    if (std::isfinite(directTemperature) && directTemperature >= segmentLowerBound - 1.0e-9 &&
        directTemperature <= segmentUpperBound + 1.0e-9) {
        temperatureKelvinOut = std::clamp(directTemperature, segmentLowerBound, segmentUpperBound);
        return true;
    }
    return false;
}

} // namespace derivean::simulation::surfaceFlow::detail
