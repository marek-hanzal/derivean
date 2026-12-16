#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <cmath>

namespace derivean::simulation::thermodynamics {
namespace {

[[nodiscard]] bool isValidSimonGlatzelCurve(const SimonGlatzelCurve& curve) noexcept {
    return std::isfinite(curve.referenceTemperatureKelvin) && curve.referenceTemperatureKelvin > 0.0 &&
           std::isfinite(curve.pressureScalePascals) && curve.pressureScalePascals >= 0.0 &&
           std::isfinite(curve.exponent) && curve.exponent >= 0.0;
}

[[nodiscard]] bool isUnitIntervalFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0 && value <= 1.0;
}

[[nodiscard]] bool isNonNegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

[[nodiscard]] bool isValidOpticalAndPetrologicFields(const MaterialEquationOfState& equation) noexcept {
    const bool opticalValid = isUnitIntervalFinite(equation.matteAlbedoRed) &&
                              isUnitIntervalFinite(equation.matteAlbedoGreen) &&
                              isUnitIntervalFinite(equation.matteAlbedoBlue);
    const bool differentiationValid =
        isUnitIntervalFinite(equation.partialMeltDifferentiationFraction) &&
        isNonNegativeFinite(equation.minimumDifferentiationPressurePascals) &&
        isNonNegativeFinite(equation.maximumDifferentiationPressurePascals) &&
        equation.maximumDifferentiationPressurePascals >= equation.minimumDifferentiationPressurePascals;
    const bool metamorphicValid = isNonNegativeFinite(equation.metamorphicTransitionPressurePascals) &&
                                  std::isfinite(equation.metamorphicTransitionTemperatureKelvin) &&
                                  equation.metamorphicTransitionTemperatureKelvin > 0.0 &&
                                  std::isfinite(equation.metamorphicClapeyronSlopePascalsPerKelvin) &&
                                  isNonNegativeFinite(equation.metamorphicMinimumReactionTemperatureKelvin) &&
                                  isNonNegativeFinite(equation.metamorphicTimescaleSeconds);
    const bool volatileValid = isNonNegativeFinite(equation.volatileCondensationTemperatureKelvin) &&
                               isNonNegativeFinite(equation.volcanicExsolutionPartitionFactor);
    return opticalValid && differentiationValid && metamorphicValid && volatileValid;
}

} // namespace

bool isValidMaterialEquationOfState(const MaterialEquationOfState& equation) {
    const bool liquidusValid = !equation.liquidus || isValidSimonGlatzelCurve(*equation.liquidus);
    const bool thermalValid = isNonNegativeFinite(equation.thermalConductivityWattsPerMeterKelvin) &&
                              isUnitIntervalFinite(equation.surfaceThermalEmissivity) &&
                              isUnitIntervalFinite(equation.surfaceBondAlbedo) &&
                              isNonNegativeFinite(equation.radiogenicReferenceAgeSeconds);
    const bool mobilityValid =
        isNonNegativeFinite(equation.liquidViscosityPascalSeconds) &&
        isNonNegativeFinite(equation.solidReferenceViscosityPascalSeconds) &&
        isNonNegativeFinite(equation.solidActivationEnergyJoulesPerMole) &&
        isNonNegativeFinite(equation.activationVolumeCubicMetersPerMole) &&
        isNonNegativeFinite(equation.solidReferenceTemperatureKelvin) &&
        isNonNegativeFinite(equation.solidReferencePressurePascals) &&
        isNonNegativeFinite(equation.highPressureCreepTransitionPressurePascals) &&
        isNonNegativeFinite(equation.highPressureCreepTransitionWidthPascals) &&
        std::isfinite(equation.highPressureCreepViscosityMultiplier) &&
        equation.highPressureCreepViscosityMultiplier >= 1.0 &&
        (!(equation.liquidViscosityPascalSeconds > 0.0 && equation.solidReferenceViscosityPascalSeconds > 0.0) ||
         equation.solidReferenceViscosityPascalSeconds >= equation.liquidViscosityPascalSeconds) &&
        isUnitIntervalFinite(equation.meltPercolationThreshold) &&
        isUnitIntervalFinite(equation.porousMeltExtractionThreshold) &&
        isNonNegativeFinite(equation.characteristicDropletDiameterMeters);
    const bool brittleValid =
        isNonNegativeFinite(equation.internalFrictionCoefficient) && isNonNegativeFinite(equation.cohesionPascals);
    if (!thermalValid || !mobilityValid || !brittleValid || !isValidOpticalAndPetrologicFields(equation)) {
        return false;
    }
    for (const auto& isotope : equation.radiogenicIsotopes) {
        if (!isNonNegativeFinite(isotope.presentHeatProductionWattsPerKilogram) ||
            !isNonNegativeFinite(isotope.halfLifeSeconds)) {
            return false;
        }
        if (isotope.presentHeatProductionWattsPerKilogram > 0.0 && !(isotope.halfLifeSeconds > 0.0)) {
            return false;
        }
    }
    return isValidSimonGlatzelCurve(equation.solidus) && liquidusValid && std::isfinite(equation.meltingBandKelvin) &&
           equation.meltingBandKelvin > 0.0 && std::isfinite(equation.specificHeatCapacityJoulesPerKilogramKelvin) &&
           equation.specificHeatCapacityJoulesPerKilogramKelvin > 0.0 &&
           isNonNegativeFinite(equation.latentHeatOfFusionJoulesPerKilogram) &&
           std::isfinite(equation.referenceDensityKilogramsPerCubicMeter) &&
           equation.referenceDensityKilogramsPerCubicMeter > 0.0 &&
           isNonNegativeFinite(equation.referenceBulkModulusPascals) &&
           isNonNegativeFinite(equation.bulkModulusPressureDerivative) &&
           isNonNegativeFinite(equation.thermalExpansionCoefficientPerKelvin) &&
           isNonNegativeFinite(equation.meltingExpansionFraction) &&
           std::isfinite(equation.referenceTemperatureKelvin) && equation.referenceTemperatureKelvin > 0.0 &&
           isNonNegativeFinite(equation.maximumPressurePascals) && std::isfinite(equation.maximumTemperatureKelvin) &&
           equation.maximumTemperatureKelvin > 0.0;
}

} // namespace derivean::simulation::thermodynamics
