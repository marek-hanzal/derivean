#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateMoltenSilicateArchetype(
    const core::Vector3Double& /*queryPositionMeters*/, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double /*horizontalFilterWidthMeters*/ = 0.25) noexcept {
    const double surfaceElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, silicateSolidusTemperatureKelvin);
    const double liquidFraction = sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - surfaceElevationMeters,
        .linearAlbedoRgb = chilledSilicateCrustAlbedoRgb,
        .roughness = chilledSilicateCrustRoughness,
        .temperatureKelvin = static_cast<float>(temperatureKelvin),
        .moltenCrustWeight = 0.0f,
        .isFallbackGrey = false,
    };
    if (liquidFraction > moltenSilicateMinimumLiquidFraction || temperatureKelvin >= silicateSolidusTemperatureKelvin) {
        const double referenceCrustDepthMeters =
            std::clamp(sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters),
                       moltenMinimumCrustReferenceMeters, moltenMaximumFluidDepthReferenceMeters);
        const double effectiveMeltFraction =
            std::max(liquidFraction, evaluateHermiteSmoothStep(silicateSolidusTemperatureKelvin,
                                                               silicateLiquidusTemperatureKelvin, temperatureKelvin));
        result.fluid = ArchetypeFluidSample{
            .hasFluid = true,
            .fluidSurfaceElevationMeters = surfaceElevationMeters,
            .fluidDepthMeters =
                std::max(moltenMinimumFluidDepthMeters, effectiveMeltFraction * referenceCrustDepthMeters),
            .fluidTemperatureKelvin = static_cast<float>(temperatureKelvin),
            .fluidMeltFraction = static_cast<float>(std::clamp(effectiveMeltFraction, 0.0, 1.0)),
            .coolingCrustSkinFraction = static_cast<float>(std::clamp(1.0 - effectiveMeltFraction, 0.0, 1.0)),
            .flowVelocityMetersPerSecond =
                static_cast<float>(sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond)),
            .opticalAbsorptionRgb = moltenSilicateOpticalAbsorptionRgb,
            .isFallback = false,
        };
    }
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
