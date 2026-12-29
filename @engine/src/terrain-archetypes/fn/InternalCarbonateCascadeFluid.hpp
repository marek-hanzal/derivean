#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/fn/InternalTerrestrialFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Mineral-rich dissolved-carbonate optical absorption [1/m] (Pope & Fry 1997 pure water red attenuation + bright
// turquoise-emerald calcite transmission; docs/credits.md).
inline constexpr glm::vec3 carbonateCascadeOpticalAbsorptionRgb{0.52f, 0.068f, 0.052f};

[[nodiscard]] inline ArchetypeFluidSample buildCarbonateCascadeFluidSample(
    const CarbonateCascadePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    const bool hasHydrologicSupply =
        sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond) > 1.0 ||
        sanitizeClampedUnitDouble(worldContext.poreMoistureFraction) > 0.06;
    return buildTerrestrialLiquidChannelSample(
        TerrestrialLiquidChannelDescriptor{
            .surfaceElevationOffsetMeters = pointSample.fluidSurfaceElevationOffsetMeters,
            .depthMeters = pointSample.fluidDepthMeters,
            .flowVelocityMetersPerSecond = pointSample.flowVelocityMetersPerSecond,
            .aerationFraction = pointSample.aerationFraction,
            .minimumActiveDepthMeters = 0.035,
            .minimumLiquidTemperatureKelvin = 272.0,
            .flowDirectionWorldUnit = pointSample.downhillDirectionWorldUnit,
            .opticalAbsorptionRgb = carbonateCascadeOpticalAbsorptionRgb,
            .hasChannelWater = pointSample.hasChannelWater,
            .hasHydrologicSupply = hasHydrologicSupply,
            .insideChannelDomain = pointSample.corridorInteriorMask > 0.04,
        },
        worldContext);
}

} // namespace derivean::engine::terrainArchetypes::detail
