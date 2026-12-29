#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

struct TerrestrialLiquidChannelDescriptor {
    double surfaceElevationOffsetMeters = 0.0;
    double depthMeters = 0.0;
    double flowVelocityMetersPerSecond = 0.0;
    double aerationFraction = 0.0;
    double minimumActiveDepthMeters = 0.035;
    double minimumLiquidTemperatureKelvin = 272.5;
    glm::vec3 flowDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    glm::vec3 opticalAbsorptionRgb{0.52f, 0.068f, 0.052f};
    bool hasChannelWater = false;
    bool hasHydrologicSupply = false;
    bool insideChannelDomain = false;
};

// Shared terrestrial liquid-water channel sample builder (Pope & Fry 1997; Chanson 1993; docs/credits.md).
[[nodiscard]] inline ArchetypeFluidSample buildTerrestrialLiquidChannelSample(
    const TerrestrialLiquidChannelDescriptor& descriptor, const WorldArchetypeContext& worldContext) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double waterElevationMeters = baseElevationMeters + descriptor.surfaceElevationOffsetMeters;
    const double localTemperatureKelvin =
        std::max(sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin) -
                     0.0065 * descriptor.surfaceElevationOffsetMeters,
                 50.0);
    const bool liquidThermallyStable = localTemperatureKelvin > descriptor.minimumLiquidTemperatureKelvin &&
                                       localTemperatureKelvin < liquidWaterSupercriticalCutoffKelvin;
    if (!liquidThermallyStable || !descriptor.hasHydrologicSupply || !descriptor.insideChannelDomain) {
        return ArchetypeFluidSample{};
    }

    const double positiveDepthMeters = descriptor.hasChannelWater ? std::max(0.0, descriptor.depthMeters) : 0.0;
    const bool hasActiveFluid =
        descriptor.hasChannelWater && positiveDepthMeters >= descriptor.minimumActiveDepthMeters;
    return ArchetypeFluidSample{
        .hasFluid = hasActiveFluid,
        .fluidSurfaceElevationMeters = waterElevationMeters,
        .fluidDepthMeters = hasActiveFluid ? positiveDepthMeters : 0.0,
        .fluidTemperatureKelvin = static_cast<float>(localTemperatureKelvin),
        .fluidMeltFraction = 0.0f,
        .coolingCrustSkinFraction = 0.0f,
        .surfaceIceCoverFraction = 0.0f,
        .flowVelocityMetersPerSecond = static_cast<float>(std::max(0.0, descriptor.flowVelocityMetersPerSecond)),
        .flowDirectionWorldUnit = descriptor.flowDirectionWorldUnit,
        .aerationFraction = static_cast<float>(std::clamp(descriptor.aerationFraction, 0.0, 1.0)),
        .opticalAbsorptionRgb = descriptor.opticalAbsorptionRgb,
        .isFallback = false,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
