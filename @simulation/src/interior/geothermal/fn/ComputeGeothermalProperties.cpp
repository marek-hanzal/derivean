#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"

#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::interior {

double computeEffectiveBoundaryLayerThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin
) noexcept {
    const double baseThickness = std::max(configuration.convectiveBoundaryLayerMinimumThicknessMeters, 1.0);
    if (!configuration.enableMantleConvectionAndPlumes || configuration.plumeBoundaryLayerThinningSensitivity <= 0.0) {
        return baseThickness;
    }
    const double referenceTemperatureKelvin = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double anomalyKelvin = mantleTemperatureKelvin - referenceTemperatureKelvin;
    const double exponent = std::clamp(
        -configuration.plumeBoundaryLayerThinningSensitivity * (anomalyKelvin / 500.0),
        -3.5,
        2.0
    );
    return std::clamp(baseThickness * std::exp(exponent), 1.0, baseThickness * 8.0);
}

double computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double crustThicknessMeters
) noexcept {
    if (!configuration.enableMantleConvectionAndPlumes ||
        configuration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin <= 0.0) {
        return 0.0;
    }
    const double excessAboveThreshold = mantleTemperatureKelvin - configuration.plumeHeatPipeThresholdTemperatureKelvin;
    if (excessAboveThreshold <= 0.0) {
        return 0.0;
    }
    constexpr double kHeatPipeLithosphereScaleMeters = 500.0;
    const double normalizedThickness = std::max(0.0, crustThicknessMeters) / kHeatPipeLithosphereScaleMeters;
    const double lithosphereTransmission = 1.0 / (1.0 + normalizedThickness * normalizedThickness);
    const double normalizedExcess = excessAboveThreshold / 150.0;
    return configuration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin *
           normalizedExcess * normalizedExcess * lithosphereTransmission;
}

double computeMantleRayleighPrefactorPerKelvin(
    const PlanetInteriorConfiguration& configuration,
    double surfaceGravityMetersPerSecondSquared
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration) ||
        surfaceGravityMetersPerSecondSquared <= 0.0 ||
        configuration.mantleReferenceDensityKilogramsPerCubicMeter <= 0.0 ||
        configuration.mantleThermalExpansivityPerKelvin <= 0.0 ||
        configuration.mantleEffectiveThermalThicknessMeters <= 0.0 ||
        configuration.mantleThermalDiffusivitySquareMetersPerSecond <= 0.0 ||
        configuration.mantleReferenceViscosityPascalSeconds <= 0.0) {
        return 0.0;
    }
    const double upperFraction = computeActiveUpperMantleHeatCapacityFraction(configuration);
    const double upperLayerThicknessMeters = configuration.mantleEffectiveThermalThicknessMeters * upperFraction;
    const double thicknessCubed = upperLayerThicknessMeters * upperLayerThicknessMeters * upperLayerThicknessMeters;
    return (configuration.mantleReferenceDensityKilogramsPerCubicMeter *
            surfaceGravityMetersPerSecondSquared *
            configuration.mantleThermalExpansivityPerKelvin *
            thicknessCubed) /
           (configuration.mantleThermalDiffusivitySquareMetersPerSecond *
            configuration.mantleReferenceViscosityPascalSeconds);
}

double computeConvectiveEquilibriumCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin
) noexcept {
    const double temperatureContrast = std::max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const double referenceContrast = std::max(configuration.convectiveReferenceTemperatureKelvin - 300.0, 1.0);
    const double normalizedContrast = temperatureContrast / referenceContrast;
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureKelvin);
    const double convectiveFlux = std::max(
        configuration.convectiveReferenceHeatFluxWattsPerSquareMeter *
            std::pow(normalizedContrast, configuration.convectiveNusseltExponent),
        1.0e-5
    );
    const double rawThickness =
        (configuration.crustThermalConductivityWattsPerMeterKelvin * temperatureContrast) / convectiveFlux -
        boundaryLayerThickness;
    return std::clamp(rawThickness, 0.0, configuration.maximumLithosphereThicknessMeters);
}

double resolveInitialCrustThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double surfaceSolidFraction,
    bool isMoltenSilicateRegime
) noexcept {
    if (configuration.initialCrustThicknessMeters >= 0.0) {
        return std::clamp(
            configuration.initialCrustThicknessMeters, 0.0, configuration.maximumLithosphereThicknessMeters
        );
    }
    if (isMoltenSilicateRegime &&
        surfaceSolidFraction < material::rheologicalLockupSolidFraction &&
        surfaceTemperatureKelvin >= configuration.crustSolidusTemperatureKelvin) {
        return 0.0;
    }
    return computeConvectiveEquilibriumCrustThicknessMeters(
        configuration, mantleTemperatureKelvin, surfaceTemperatureKelvin
    );
}

double computeInstantaneousGeothermalFluxWattsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration,
    double mantleTemperatureKelvin,
    double surfaceTemperatureKelvin,
    double crustThicknessMeters
) noexcept {
    if (!configuration.enableInteriorGeothermalHeat) {
        return 0.0;
    }
    const double boundaryLayerThickness =
        computeEffectiveBoundaryLayerThicknessMeters(configuration, mantleTemperatureKelvin);
    const double effectiveThickness = std::max(std::max(0.0, crustThicknessMeters) + boundaryLayerThickness, 1.0);
    const double conductiveConductance = configuration.crustThermalConductivityWattsPerMeterKelvin / effectiveThickness;
    const double heatPipeConductance = computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(
        configuration, mantleTemperatureKelvin, crustThicknessMeters
    );
    return (conductiveConductance + heatPipeConductance) * (mantleTemperatureKelvin - surfaceTemperatureKelvin);
}

} // namespace derivean::simulation::interior
