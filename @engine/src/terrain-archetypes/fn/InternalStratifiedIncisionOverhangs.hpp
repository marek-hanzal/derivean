#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle horizontal stratigraphic bedding dip undulation so Band A 3D overhanging cornices and Band A/B/C
// horizontal coloration stay locked to the exact same physical rock horizons.
[[nodiscard]] inline double evaluateStratifiedBeddingDipOffsetMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 4.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 1'400.0, planetSeed ^ 0x424544444950ULL);
}

struct StratifiedIncisionMatterClassAssignment {
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone;
    float secondaryMatterBlend = 0.25f;
};

[[nodiscard]] inline StratifiedIncisionMatterClassAssignment selectStratifiedIncisionTierMatterClasses(
    double canonicalDepthMeters, float gentleSlopeBlend, float cliffBaseTalus, float coalescingFanWeight,
    float basaltBasementShare) noexcept {
    using namespace surfaceVolumetricTerrain;
    if (canonicalDepthMeters < 88.0) {
        return {
            .primaryMatterClass =
                canonicalDepthMeters < 32.0 ? volumetricMatterCarbonateLimestone : volumetricMatterSandstoneSedimentary,
            .secondaryMatterClass = volumetricMatterSandstoneSedimentary,
            .secondaryMatterBlend = 0.30f,
        };
    }
    if (canonicalDepthMeters < 220.0) {
        const bool isTalusShelf = coalescingFanWeight > 0.42f && gentleSlopeBlend > 0.45f;
        return {
            .primaryMatterClass = isTalusShelf ? volumetricMatterTalusScree
                                               : (gentleSlopeBlend > 0.55f ? volumetricMatterShaleFine
                                                                           : volumetricMatterSandstoneSedimentary),
            .secondaryMatterClass = volumetricMatterShaleFine,
            .secondaryMatterBlend = std::max(0.40f * gentleSlopeBlend, coalescingFanWeight),
        };
    }
    if (canonicalDepthMeters < 358.0) {
        return {
            .primaryMatterClass = volumetricMatterCarbonateLimestone,
            .secondaryMatterClass = volumetricMatterSandstoneSedimentary,
            .secondaryMatterBlend = 0.35f,
        };
    }
    if (canonicalDepthMeters < 438.0) {
        return {
            .primaryMatterClass = cliffBaseTalus > 0.35f ? volumetricMatterTalusScree : volumetricMatterShaleFine,
            .secondaryMatterClass = volumetricMatterTalusScree,
            .secondaryMatterBlend = cliffBaseTalus,
        };
    }
    return {
        .primaryMatterClass = volumetricMatterIgneousGranite,
        .secondaryMatterClass = volumetricMatterMaficCrystalline,
        .secondaryMatterBlend = basaltBasementShare,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
