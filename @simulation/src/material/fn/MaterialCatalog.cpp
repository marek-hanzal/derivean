#include "material/fn/MaterialCatalog.hpp"

#include "material/catalog/fn/BuildBaseMaterialCatalog.hpp"

#include <algorithm>

namespace derivean::simulation::material {

namespace {

inline constexpr auto baseMaterialCatalog = buildBaseMaterialCatalog();

} // namespace

MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept {
    const MaterialIdentifier baseMaterial = extractBaseMaterial(materialIdentifier);
    const std::size_t baseIndex = static_cast<std::size_t>(baseMaterial);
    MaterialProperties properties =
        (baseIndex < baseMaterialCatalog.size())
            ? baseMaterialCatalog[baseIndex]
            : baseMaterialCatalog[static_cast<std::size_t>(MaterialIdentifier::SilicateMagma)];

    if (isMoltenMaterial(materialIdentifier) && baseMaterial != MaterialIdentifier::SilicateMagma) {
        if (baseMaterial == MaterialIdentifier::Ice || baseMaterial == MaterialIdentifier::Water) {
            return baseMaterialCatalog[static_cast<std::size_t>(MaterialIdentifier::Water)];
        }
        // Molten rock preserves its parent lithology's chemistry and rheology family (VFT for
        // silicate melts, Newtonian for ionic/metallic melts such as halite, carbonate, and ore)
        // while switching to liquid melt density (~12% silicate melt expansion) and zero yield strength.
        properties.phase = MaterialPhase::Liquid;
        const bool hasSilicateVogelFulcherModel = (properties.vogelFulcherConstantB > 0.0);
        properties.rheologyModel =
            hasSilicateVogelFulcherModel ? RheologyModel::VogelFulcherTammannMelt : RheologyModel::NewtonianFluid;
        properties.referenceDensityKilogramsPerCubicMeter *= 0.88;
        properties.referenceTemperatureKelvin = std::max(properties.liquidusTemperatureKelvin, 1800.0);
        if (hasSilicateVogelFulcherModel) {
            properties.specificHeatCapacityJoulesPerKilogramKelvin =
                std::max(properties.specificHeatCapacityJoulesPerKilogramKelvin, 1200.0);
            properties.thermalEmissivity = 0.96;
        }
        properties.frictionAngleDegrees = 0.0;
        properties.slidingFrictionCoefficient = 0.0;
        properties.porosityFraction = 0.0;
        properties.hydraulicConductivityMetersPerSecond = 0.0;
        properties.surfaceRoughness = 0.45;
    }
    return properties;
}

} // namespace derivean::simulation::material
