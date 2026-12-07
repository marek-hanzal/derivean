// Cohesive static interior property formulas, initial-state seeding helpers, and GPU uniform evaluators (396 lines).
#include "interior/fn/InteriorProperties.hpp"

#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

namespace {

struct RadiogenicIsotope {
    double presentPowerWattsPerKilogram;
    double halfLifeSeconds;
};

std::array<RadiogenicIsotope, 4> getRadiogenicIsotopes(const PlanetInteriorConfiguration& configuration) noexcept {
    return {{
        {configuration.uranium238PresentPowerWattsPerKilogram, configuration.uranium238HalfLifeSeconds},
        {configuration.uranium235PresentPowerWattsPerKilogram, configuration.uranium235HalfLifeSeconds},
        {configuration.thorium232PresentPowerWattsPerKilogram, configuration.thorium232HalfLifeSeconds},
        {configuration.potassium40PresentPowerWattsPerKilogram, configuration.potassium40HalfLifeSeconds},
    }};
}

bool isSilicateMagmaRegime(material::MaterialIdentifier primaryFluidMaterial) noexcept {
    const auto baseMaterial = material::extractBaseMaterial(primaryFluidMaterial);
    return baseMaterial == material::MaterialIdentifier::Peridotite ||
           baseMaterial == material::MaterialIdentifier::Basalt ||
           baseMaterial == material::MaterialIdentifier::Andesite ||
           baseMaterial == material::MaterialIdentifier::Granite ||
           baseMaterial == material::MaterialIdentifier::Rhyolite ||
           baseMaterial == material::MaterialIdentifier::Komatiite ||
           baseMaterial == material::MaterialIdentifier::SilicateMagma;
}

} // namespace

double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    return std::max(0.0, configuration.mantleReferenceDensityKilogramsPerCubicMeter) *
           std::max(0.0, configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin) *
           std::max(0.0, configuration.mantleEffectiveThermalThicknessMeters);
}

bool isTwoLayerMantleConvectionActive(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    return configuration.enableInteriorGeothermalHeat &&
           configuration.enableMantleConvectionAndPlumes &&
           configuration.upperMantleHeatCapacityFraction > 0.0 &&
           configuration.upperMantleHeatCapacityFraction < 1.0;
}

double computeActiveUpperMantleHeatCapacityFraction(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return 1.0;
    }
    return std::clamp(configuration.upperMantleHeatCapacityFraction, 0.01, 0.99);
}

double computeUpperMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return std::max(
            configuration.initialMantlePotentialTemperatureKelvin,
            configuration.minimumMantleTemperatureKelvin
        );
    }
    return std::max(
        configuration.initialMantlePotentialTemperatureKelvin + configuration.upperMantleInitialTemperatureOffsetKelvin,
        configuration.minimumMantleTemperatureKelvin
    );
}

double computeLowerMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return std::max(
            configuration.initialMantlePotentialTemperatureKelvin,
            configuration.minimumMantleTemperatureKelvin
        );
    }
    const double upperFraction = computeActiveUpperMantleHeatCapacityFraction(configuration);
    const double lowerFraction = 1.0 - upperFraction;
    const double upperReference = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double actualUpperOffset = upperReference - configuration.initialMantlePotentialTemperatureKelvin;
    return std::max(
        configuration.initialMantlePotentialTemperatureKelvin - (upperFraction / lowerFraction) * actualUpperOffset,
        configuration.minimumMantleTemperatureKelvin
    );
}

double computeInstantaneousRadiogenicPowerWattsPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double planetaryAgeSeconds
) noexcept {
    if (!configuration.enableRadiogenicDecay) {
        return 0.0;
    }
    const double clampedAgeSeconds = std::max(0.0, planetaryAgeSeconds);
    const double timeBeforePresentSeconds = configuration.radiogenicReferenceAgeSeconds - clampedAgeSeconds;
    double totalPowerWattsPerKilogram = 0.0;

    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        totalPowerWattsPerKilogram +=
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentSeconds);
    }
    return totalPowerWattsPerKilogram;
}

double computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept {
    if (!configuration.enableRadiogenicDecay || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const double clampedStartAgeSeconds = std::max(0.0, startPlanetaryAgeSeconds);
    const double timeBeforePresentAtStart = configuration.radiogenicReferenceAgeSeconds - clampedStartAgeSeconds;
    double totalSpecificEnergyJoulesPerKilogram = 0.0;

    // Exact closed-form analytical integral over [t0, t0 + dt] (Turcotte & Schubert 2014).
    for (const RadiogenicIsotope& isotope : getRadiogenicIsotopes(configuration)) {
        if (isotope.presentPowerWattsPerKilogram <= 0.0 || isotope.halfLifeSeconds <= 0.0) {
            continue;
        }
        const double decayConstant = std::numbers::ln2 / isotope.halfLifeSeconds;
        const double powerAtStart =
            isotope.presentPowerWattsPerKilogram * std::exp(decayConstant * timeBeforePresentAtStart);
        const double decayArgument = decayConstant * deltaSeconds;
        const double integratedDuration = (decayArgument < 1.0e-7)
            ? (deltaSeconds * (1.0 - 0.5 * decayArgument + (1.0 / 6.0) * decayArgument * decayArgument))
            : (-std::expm1(-decayArgument) / decayConstant);
        totalSpecificEnergyJoulesPerKilogram += powerAtStart * integratedDuration;
    }
    return totalSpecificEnergyJoulesPerKilogram;
}

double computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration,
    double startPlanetaryAgeSeconds,
    double deltaSeconds
) noexcept {
    if (configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    return computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
               configuration, startPlanetaryAgeSeconds, deltaSeconds
           ) /
           configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
}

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

double computeCrustBulkDensityKilogramsPerCubicMeter(
    const PlanetInteriorConfiguration& configuration,
    double crustFelsicFraction
) noexcept {
    const double ultramaficDensity = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double felsicDensity = std::max(configuration.felsicCrustReferenceDensityKilogramsPerCubicMeter, 1000.0);
    const double clampedFraction = std::clamp(crustFelsicFraction, 0.0, 1.0);
    const double specificVolume = clampedFraction / felsicDensity + (1.0 - clampedFraction) / ultramaficDensity;
    return 1.0 / std::max(specificVolume, 1.0e-12);
}

double computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    const double mantleDensity = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double upperFraction = isTwoLayerMantleConvectionActive(configuration)
        ? std::clamp(configuration.upperMantleHeatCapacityFraction, 0.01, 0.99)
        : 1.0;
    const double upperThicknessMeters =
        std::max(configuration.mantleEffectiveThermalThicknessMeters, 1000.0) * upperFraction;
    return mantleDensity * upperThicknessMeters;
}

double computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    constexpr double kPrimitiveMantleFelsicFraction = 0.10;
    return kPrimitiveMantleFelsicFraction * computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(configuration);
}

double computeAsthenosphereLog10ViscosityPascalSeconds(
    const PlanetInteriorConfiguration& configuration,
    double upperMantleTemperatureKelvin
) noexcept {
    const double referenceViscosity = std::max(configuration.mantleReferenceViscosityPascalSeconds, 1.0e15);
    const double log10Reference = std::log10(referenceViscosity);
    const double viscosityScaleKelvin = std::max(configuration.mantleViscosityTemperatureScaleKelvin, 1.0);
    const double upperReferenceTemperature = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double deltaLog10 = -(upperMantleTemperatureKelvin - upperReferenceTemperature) / (viscosityScaleKelvin * std::numbers::ln10);
    return std::clamp(log10Reference + deltaLog10, 18.0, 25.0);
}

double computeMechanicalLithosphereThicknessMeters(
    const PlanetInteriorConfiguration& configuration,
    double conductiveLidThicknessMeters,
    double chemicalCrustThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept {
    const double safeLid = std::max(conductiveLidThicknessMeters, 0.0);
    const double safeChemicalCrust = std::max(chemicalCrustThicknessMeters, 0.0);
    const double maximumLithosphere = std::max(configuration.maximumLithosphereThicknessMeters, 1.0);
    const double lithosphericIsotherm = configuration.lithosphericIsothermTemperatureKelvin;

    double thermalRigidDepth = 0.0;
    if (surfaceTemperatureKelvin < lithosphericIsotherm) {
        const double denominator = std::max(upperMantleTemperatureKelvin - surfaceTemperatureKelvin, 50.0);
        const double isothermRatio = std::clamp((lithosphericIsotherm - surfaceTemperatureKelvin) / denominator, 0.0, 1.5);
        thermalRigidDepth = safeLid * (1.0 + 0.35 * isothermRatio);
    }
    return std::clamp(std::max(safeChemicalCrust, thermalRigidDepth), 0.0, maximumLithosphere);
}

material::MaterialIdentifier resolveDifferentiatedCrustLithology(
    material::MaterialIdentifier primaryFluidMaterial,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction
) noexcept {
    const auto baseSolid = material::extractBaseMaterial(primaryFluidMaterial);
    if (!isSilicateMagmaRegime(primaryFluidMaterial)) {
        return baseSolid;
    }
    if (chemicalCrustThicknessMeters >= 2000.0 && crustFelsicFraction >= 0.70) {
        return material::MaterialIdentifier::Granite;
    }
    if (chemicalCrustThicknessMeters >= 400.0 && crustFelsicFraction >= 0.30) {
        return material::MaterialIdentifier::Basalt;
    }
    return baseSolid;
}

double computeIsostaticElevationMeters(
    const PlanetInteriorConfiguration& configuration,
    double chemicalCrustThicknessMeters,
    double crustFelsicFraction,
    double lithosphereThicknessMeters,
    double surfaceTemperatureKelvin,
    double upperMantleTemperatureKelvin
) noexcept {
    const double upperReferenceTemperature = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double crustDensity = computeCrustBulkDensityKilogramsPerCubicMeter(configuration, crustFelsicFraction);
    const double mantleDensity = std::max(configuration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter, 1000.0);
    const double thermalExpansivity = std::max(configuration.mantleThermalExpansivityPerKelvin, 0.0);
    const double airyChemicalElevation =
        std::max(chemicalCrustThicknessMeters, 0.0) * ((mantleDensity - crustDensity) / mantleDensity);
    const double dynamicPlumeSwell =
        thermalExpansivity * std::max(configuration.plumeDynamicSwellDepthMeters, 0.0) *
        (upperMantleTemperatureKelvin - upperReferenceTemperature);
    const double thermalLithosphereSubsidence =
        thermalExpansivity * std::max(lithosphereThicknessMeters, 0.0) * 0.5 *
        std::max(0.0, upperReferenceTemperature - surfaceTemperatureKelvin);
    return airyChemicalElevation + dynamicPlumeSwell - thermalLithosphereSubsidence;
}

} // namespace derivean::simulation::interior
