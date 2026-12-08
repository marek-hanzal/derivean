#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::gpu {

namespace {

float srgbChannelToLinear(std::uint32_t channelByte) noexcept {
    const float normalized = static_cast<float>(channelByte) / 255.0f;
    return std::pow(normalized, 2.2f);
}

GpuMaterialParameters packGpuMaterialEntry(
    simulation::material::MaterialIdentifier identifier,
    const simulation::planet::PlanetConfiguration& planetConfiguration
) noexcept {
    const auto properties = simulation::material::getMaterialProperties(identifier);
    const double coulombTangent = simulation::material::computeCoulombFrictionTangent(identifier);

    const std::uint32_t colorHex = properties.drySurfaceColorHex;
    const float linearRed = srgbChannelToLinear((colorHex >> 16U) & 0xFFU);
    const float linearGreen = srgbChannelToLinear((colorHex >> 8U) & 0xFFU);
    const float linearBlue = srgbChannelToLinear(colorHex & 0xFFU);

    // Packs every active simulation/rendering field from MaterialCatalog.cpp into the 6 x float4 GPU slot:
    // - Slots [0..63]: native-phase materials (optical albedo/emissivity, solid/granular/liquid properties).
    // - Slots [64..127]: molten counterparts resolved by PhaseEquilibriumCommon.slang::resolveThermodynamicMaterialIndex
    //   for Rock <-> MoltenRock and SilicateMagma <-> Basalt; Water <-> Ice resolves to native slot 11 (Water)
    //   so conserved enthalpy reference scale and L_f = 333,500 J/kg stay invariant across freezing/melting, while
    //   solidSpecificHeatCapacityRatio preserves distinct solid-phase c_p (Ice Ih 2097 vs Water 4182 J/(kg*K)).
    const float vogelFulcherAOrReferenceViscosity =
        (properties.rheologyModel == simulation::material::RheologyModel::VogelFulcherTammannMelt)
            ? static_cast<float>(properties.vogelFulcherConstantA)
            : static_cast<float>(properties.referenceDynamicViscosityPascalSeconds);

    const double effectiveMinimumTemperatureKelvin =
        planetConfiguration.enableRadiativeCoolingToSpace
            ? std::min(planetConfiguration.minimumTemperatureKelvin, planetConfiguration.spaceBackgroundTemperatureKelvin)
            : planetConfiguration.minimumTemperatureKelvin;
    const float minimumTemperature = static_cast<float>(effectiveMinimumTemperatureKelvin);
    const float maximumTemperature = static_cast<float>(planetConfiguration.maximumTemperatureKelvin);
    const double safeDensity = std::max(properties.referenceDensityKilogramsPerCubicMeter, 1.0);
    const double safeSpecificHeat = std::max(properties.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    const float solidSpecificHeatCapacityRatio = static_cast<float>(
        simulation::material::computeSolidSpecificHeatCapacityRatio(identifier)
    );

    return GpuMaterialParameters{
        static_cast<float>(properties.referenceDensityKilogramsPerCubicMeter),
        static_cast<float>(1.0 / safeDensity),
        static_cast<float>(properties.solidusTemperatureKelvin),
        static_cast<float>(properties.liquidusTemperatureKelvin),
        static_cast<float>(static_cast<std::uint32_t>(properties.rheologyModel)),
        vogelFulcherAOrReferenceViscosity,
        static_cast<float>(properties.vogelFulcherConstantB),
        static_cast<float>(properties.vogelFulcherConstantC),
        static_cast<float>(properties.basalDragCoefficient),
        static_cast<float>(coulombTangent),
        minimumTemperature,
        maximumTemperature,
        linearRed,
        linearGreen,
        linearBlue,
        static_cast<float>(properties.thermalEmissivity),
        static_cast<float>(properties.specificHeatCapacityJoulesPerKilogramKelvin),
        static_cast<float>(1.0 / (safeDensity * safeSpecificHeat)),
        static_cast<float>(properties.thermalConductivityWattsPerMeterKelvin),
        static_cast<float>(properties.latentHeatFusionJoulesPerKilogram),
        solidSpecificHeatCapacityRatio,
        static_cast<float>(properties.refractiveIndexRelativeToAir),
        properties.phase == simulation::material::MaterialPhase::Liquid ? 1.0f : 0.0f,
        0.0f,
    };
}

} // namespace

std::vector<GpuMaterialParameters> buildGpuMaterialParametersTable(
    const simulation::planet::PlanetConfiguration& planetConfiguration
) {
    std::vector<GpuMaterialParameters> table(simulation::material::gpuMaterialTableSlotCount);
    const std::uint32_t baseCount =
        static_cast<std::uint32_t>(simulation::material::MaterialIdentifier::BaseMaterialCount);
    for (std::uint32_t baseIndex = 0U; baseIndex < simulation::material::maximumBaseMaterialSlots; ++baseIndex) {
        const auto identifier =
            (baseIndex < baseCount)
                ? static_cast<simulation::material::MaterialIdentifier>(baseIndex)
                : simulation::material::MaterialIdentifier::SilicateMagma;
        table[baseIndex] = packGpuMaterialEntry(identifier, planetConfiguration);
        table[baseIndex + simulation::material::maximumBaseMaterialSlots] =
            packGpuMaterialEntry(simulation::material::makeMoltenMaterial(identifier), planetConfiguration);
    }
    return table;
}

} // namespace derivean::engine::gpu
