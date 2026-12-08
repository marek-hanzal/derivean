#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"

#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::interior {

namespace {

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
