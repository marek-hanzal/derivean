#pragma once

#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalDetailSample.hpp"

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

} // namespace derivean::engine::terrainArchetypes::detail
