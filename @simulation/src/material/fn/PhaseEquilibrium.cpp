#include "material/fn/PhaseEquilibrium.hpp"

#include "material/fn/MaterialCatalog.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::material {

MaterialIdentifier resolveThermodynamicMaterialIdentifier(MaterialIdentifier materialIdentifier) noexcept {
    const MaterialIdentifier baseMaterial = extractBaseMaterial(materialIdentifier);
    if (baseMaterial == MaterialIdentifier::Water || baseMaterial == MaterialIdentifier::Ice) {
        return MaterialIdentifier::Water;
    }
    if (baseMaterial == MaterialIdentifier::SilicateMagma) {
        return MaterialIdentifier::SilicateMagma;
    }
    const MaterialProperties baseProperties = getMaterialProperties(baseMaterial);
    if (isMoltenMaterial(materialIdentifier) ||
        (baseProperties.rheologyModel == RheologyModel::RigidSolid &&
         baseProperties.solidusTemperatureKelvin > 0.0 &&
         baseProperties.latentHeatFusionJoulesPerKilogram > 0.0)) {
        return makeMoltenMaterial(baseMaterial);
    }
    return materialIdentifier;
}

double computeLatentTemperatureEquivalentKelvin(const MaterialProperties& properties) noexcept {
    if (properties.rheologyModel == RheologyModel::GranularCoulomb ||
        properties.solidusTemperatureKelvin <= 0.0 ||
        properties.latentHeatFusionJoulesPerKilogram <= 0.0 ||
        properties.specificHeatCapacityJoulesPerKilogramKelvin <= 0.0) {
        return 0.0;
    }
    return properties.latentHeatFusionJoulesPerKilogram / properties.specificHeatCapacityJoulesPerKilogramKelvin;
}

double computeSpecificEnthalpyEquivalentKelvin(
    double temperatureKelvin,
    MaterialIdentifier materialIdentifier
) noexcept {
    const MaterialIdentifier thermodynamicMaterial = resolveThermodynamicMaterialIdentifier(materialIdentifier);
    const MaterialProperties properties = getMaterialProperties(thermodynamicMaterial);
    const double latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(properties);
    if (latentTemperatureEquivalent <= 0.0) {
        return temperatureKelvin;
    }
    const double solidus = properties.solidusTemperatureKelvin;
    const double liquidus = std::max(properties.liquidusTemperatureKelvin, solidus);
    if (temperatureKelvin <= solidus) {
        return temperatureKelvin;
    }
    if (temperatureKelvin >= liquidus) {
        return temperatureKelvin + latentTemperatureEquivalent;
    }
    const double meltFraction = (temperatureKelvin - solidus) / (liquidus - solidus);
    return temperatureKelvin + meltFraction * latentTemperatureEquivalent;
}

PhaseEquilibriumState equilibratePhaseFromEnthalpy(
    double specificEnthalpyEquivalentKelvin,
    MaterialIdentifier lithologyMaterialIdentifier
) noexcept {
    const MaterialIdentifier baseLithology = extractBaseMaterial(lithologyMaterialIdentifier);
    const MaterialIdentifier thermodynamicMaterial = resolveThermodynamicMaterialIdentifier(lithologyMaterialIdentifier);
    const MaterialProperties properties = getMaterialProperties(thermodynamicMaterial);
    const double latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(properties);

    PhaseEquilibriumState equilibrium{};
    if (latentTemperatureEquivalent <= 0.0) {
        equilibrium.temperatureKelvin = specificEnthalpyEquivalentKelvin;
        equilibrium.solidFraction = (properties.phase == MaterialPhase::Solid) ? 1.0 : 0.0;
        equilibrium.meltFraction = 1.0 - equilibrium.solidFraction;
        equilibrium.effectiveMaterialIdentifier = lithologyMaterialIdentifier;
        equilibrium.isRheologicallyLocked = (equilibrium.solidFraction >= rheologicalLockupSolidFraction);
        return equilibrium;
    }

    const double solidus = properties.solidusTemperatureKelvin;
    const double liquidus = std::max(properties.liquidusTemperatureKelvin, solidus);
    const double enthalpySolidus = solidus;
    const double enthalpyLiquidus = liquidus + latentTemperatureEquivalent;

    if (specificEnthalpyEquivalentKelvin <= enthalpySolidus) {
        equilibrium.temperatureKelvin = specificEnthalpyEquivalentKelvin;
        equilibrium.meltFraction = 0.0;
        equilibrium.solidFraction = 1.0;
    } else if (specificEnthalpyEquivalentKelvin >= enthalpyLiquidus) {
        equilibrium.temperatureKelvin = specificEnthalpyEquivalentKelvin - latentTemperatureEquivalent;
        equilibrium.meltFraction = 1.0;
        equilibrium.solidFraction = 0.0;
    } else {
        const double denominator = std::max(enthalpyLiquidus - enthalpySolidus, 1.0e-9);
        equilibrium.meltFraction = std::clamp((specificEnthalpyEquivalentKelvin - enthalpySolidus) / denominator, 0.0, 1.0);
        equilibrium.solidFraction = 1.0 - equilibrium.meltFraction;
        equilibrium.temperatureKelvin = solidus + equilibrium.meltFraction * (liquidus - solidus);
    }

    equilibrium.isRheologicallyLocked = (equilibrium.solidFraction >= rheologicalLockupSolidFraction);
    if (baseLithology == MaterialIdentifier::Water || baseLithology == MaterialIdentifier::Ice) {
        equilibrium.effectiveMaterialIdentifier =
            equilibrium.isRheologicallyLocked ? MaterialIdentifier::Ice : MaterialIdentifier::Water;
    } else if (baseLithology == MaterialIdentifier::SilicateMagma) {
        equilibrium.effectiveMaterialIdentifier =
            equilibrium.isRheologicallyLocked ? MaterialIdentifier::Basalt : MaterialIdentifier::SilicateMagma;
    } else if (properties.rheologyModel == RheologyModel::VogelFulcherTammannMelt ||
               properties.rheologyModel == RheologyModel::RigidSolid ||
               isMoltenMaterial(lithologyMaterialIdentifier)) {
        equilibrium.effectiveMaterialIdentifier =
            equilibrium.isRheologicallyLocked ? baseLithology : makeMoltenMaterial(baseLithology);
    } else {
        equilibrium.effectiveMaterialIdentifier = lithologyMaterialIdentifier;
    }
    return equilibrium;
}

double computeMobileLiquidFraction(double solidFraction) noexcept {
    const double clampedSolid = std::clamp(solidFraction, 0.0, 1.0);
    if (clampedSolid >= rheologicalLockupSolidFraction) {
        return 0.0;
    }
    return std::clamp(1.0 - (clampedSolid / rheologicalLockupSolidFraction), 0.0, 1.0);
}

double computeSuspensionDynamicViscosityPascalSeconds(
    MaterialIdentifier lithologyMaterialIdentifier,
    double temperatureKelvin,
    double solidFraction
) noexcept {
    const double clampedSolid = std::clamp(solidFraction, 0.0, 1.0);
    if (clampedSolid >= rheologicalLockupSolidFraction) {
        return 1.0e12;
    }
    const MaterialIdentifier thermodynamicMaterial = resolveThermodynamicMaterialIdentifier(lithologyMaterialIdentifier);
    const double meltViscosity = computeDynamicViscosityPascalSeconds(thermodynamicMaterial, temperatureKelvin);
    if (clampedSolid <= 0.0) {
        return meltViscosity;
    }
    // Roscoe (1952) / Costa et al. (2009) crystal-suspension viscosity divergence toward packing lockup.
    const double mobileFraction = std::max(1.0 - (clampedSolid / rheologicalLockupSolidFraction), 1.0e-3);
    const double roscoeFactor = std::pow(mobileFraction, -2.5);
    return std::min(meltViscosity * roscoeFactor, 1.0e12);
}

} // namespace derivean::simulation::material
