#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 5 (Unified Matter/Optical Projection): packs canonical surface matter into a 3D detail material override.
[[nodiscard]] inline ArchetypeThreeDimensionalDetailSample buildThreeDimensionalDetailSampleFromMatter(
    const ArchetypeSurfaceMatterSample& surfaceMatter) noexcept {
    return ArchetypeThreeDimensionalDetailSample{
        .hasMaterialOverride = true,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .wetnessFraction = surfaceMatter.wetnessFraction,
        .snowIceCoverFraction = surfaceMatter.snowIceCoverFraction,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
    };
}

// Layer 5 (Unified Matter/Optical Projection): single canonical land volume + optional fluid assembler replacing seven
// per-archetype LocalFeatureArchetypeResult builder copies.
[[nodiscard]] inline LocalFeatureArchetypeResult buildLandArchetypeLocalFeatureResult(
    double queryElevationMeters, double sculptedElevationMeters, const ArchetypeSurfaceMatterSample& surfaceMatter,
    const WorldArchetypeContext& worldContext, double threeDimensionalDetailAmplitudeMeters,
    const ArchetypeFluidSample& fluidSample = ArchetypeFluidSample{}) noexcept {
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
        .snowIceCoverFraction = surfaceMatter.snowIceCoverFraction,
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(std::max(0.0, threeDimensionalDetailAmplitudeMeters)),
        .isFallbackGrey = false,
    };
    result.fluid = fluidSample;
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
