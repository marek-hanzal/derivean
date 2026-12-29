#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorFluid.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorMatter.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateHumusCanopyFloorArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const HumusCanopyFloorMacroSample macroSample =
        evaluateHumusCanopyFloorMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.point.reliefMeters;
    const HumusCanopyFloorMatterResult surfaceMatter =
        evaluateHumusCanopyFloorSurfaceMatter(queryPositionMeters, sculptedElevationMeters,
                                              macroSample.macroUpwardNormalCosine, macroSample.point, worldContext);
    const double threeDimensionalNyquist =
        evaluateWavelengthNyquistWeight(12.5, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double streamExclusion = 1.0 - evaluateHermiteSmoothStep(0.02, 0.25, macroSample.point.streamWaterMask);
    const double bankOrSlumpGate =
        streamExclusion * evaluateHermiteSmoothStep(0.18, 0.56, macroSample.point.cutBankWallMask);

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = surfaceMatter.wetnessFraction,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = 0.0f,
        .bareBedrockExposure = 0.0f,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(1.55 * threeDimensionalNyquist * bankOrSlumpGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    result.fluid = buildHumusCanopyFloorFluidSample(macroSample.point, worldContext);
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
