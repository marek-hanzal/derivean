#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionField.hpp"
#include "terrain-archetypes/fn/InternalTerrestrialFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Turquoise mineral-rich incised-channel water absorption [1/m] (Pope & Fry 1997 pure water red absorption paired with
// suspended carbonate/siliciclastic turquoise-teal scatter; docs/credits.md).
inline constexpr glm::vec3 stratifiedIncisionChannelOpticalAbsorptionRgb{0.58f, 0.145f, 0.135f};

[[nodiscard]] inline ArchetypeFluidSample buildStratifiedIncisionFluidSample(
    const StratifiedIncisionPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    const bool hasChannelSupply = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond) > 0.05 ||
                                  sanitizeClampedUnitDouble(worldContext.poreMoistureFraction) > 0.005 ||
                                  sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.5) < 20.0;
    return buildTerrestrialLiquidChannelSample(
        TerrestrialLiquidChannelDescriptor{
            .surfaceElevationOffsetMeters = pointSample.fluidSurfaceElevationOffsetMeters,
            .depthMeters = pointSample.fluidDepthMeters,
            .flowVelocityMetersPerSecond = pointSample.flowVelocityMetersPerSecond,
            .aerationFraction = pointSample.aerationFraction,
            .minimumActiveDepthMeters = 0.04,
            .minimumLiquidTemperatureKelvin = 272.5,
            .flowDirectionWorldUnit = pointSample.downstreamDirectionWorldUnit,
            .opticalAbsorptionRgb = stratifiedIncisionChannelOpticalAbsorptionRgb,
            .hasChannelWater = pointSample.hasChannelWater,
            .hasHydrologicSupply = hasChannelSupply,
            .insideChannelDomain = pointSample.trunkNormalizedCoordinate < 0.085,
        },
        worldContext);
}

} // namespace derivean::engine::terrainArchetypes::detail
