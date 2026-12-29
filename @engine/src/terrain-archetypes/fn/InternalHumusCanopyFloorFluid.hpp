#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalTerrestrialFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Clear cool humic-woodland channel optical absorption [1/m] (Pope & Fry 1997 water baseline with mild cool organic
// attenuation showing submerged pebbles clearly across 0.2..0.75 m depth; docs/credits.md).
inline constexpr glm::vec3 humusCanopyChannelOpticalAbsorptionRgb{0.54f, 0.24f, 0.30f};

[[nodiscard]] inline ArchetypeFluidSample buildHumusCanopyFloorFluidSample(
    const HumusCanopyFloorPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    const bool hasHydrologicSupply =
        sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond) > 1.0 ||
        sanitizeClampedUnitDouble(worldContext.poreMoistureFraction) > 0.08;
    return buildTerrestrialLiquidChannelSample(
        TerrestrialLiquidChannelDescriptor{
            .surfaceElevationOffsetMeters = pointSample.fluidSurfaceElevationOffsetMeters,
            .depthMeters = pointSample.fluidDepthMeters,
            .flowVelocityMetersPerSecond = pointSample.flowVelocityMetersPerSecond,
            .aerationFraction = pointSample.aerationFraction,
            .minimumActiveDepthMeters = 0.03,
            .minimumLiquidTemperatureKelvin = 272.5,
            .flowDirectionWorldUnit = pointSample.downhillDirectionWorldUnit,
            .opticalAbsorptionRgb = humusCanopyChannelOpticalAbsorptionRgb,
            .hasChannelWater = pointSample.hasChannelWater,
            .hasHydrologicSupply = hasHydrologicSupply,
            .insideChannelDomain = pointSample.lateralDistanceFromChannelMeters < 24.0,
        },
        worldContext);
}

} // namespace derivean::engine::terrainArchetypes::detail
