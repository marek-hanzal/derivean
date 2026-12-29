#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::archetypeInstances {

// Canonical shared micro-clutter category codes matched bit-for-bit across @engine and @render.
inline constexpr std::uint16_t archetypeInstanceCategoryChilledCrustBlock = 1U;
inline constexpr std::uint16_t archetypeInstanceCategoryShorelineClast = 2U;
inline constexpr std::uint16_t archetypeInstanceCategoryCarbonateRubble = 3U;
inline constexpr std::uint16_t archetypeInstanceCategoryAngularTalusBlock = 4U;
inline constexpr std::uint16_t archetypeInstanceCategoryRoundedRiverBoulder = 5U;
inline constexpr std::uint16_t archetypeInstanceCategoryGroundVegetationTuft = 6U;

inline constexpr std::size_t archetypeInstanceCategoryCount = 6U;
inline constexpr std::uint32_t archetypeInstanceInvalidCategoryIndex =
    static_cast<std::uint32_t>(archetypeInstanceCategoryCount);

static_assert(archetypeInstanceCategoryChilledCrustBlock ==
              engine::terrainArchetypes::microClutterCategoryChilledCrustBlock);
static_assert(archetypeInstanceCategoryShorelineClast == engine::terrainArchetypes::microClutterCategoryShorelineClast);
static_assert(archetypeInstanceCategoryCarbonateRubble ==
              engine::terrainArchetypes::microClutterCategoryCarbonateRubble);

// Static base mesh vertex packing: 2 float4 words (32 bytes) per vertex:
//   word 0: (localPositionEastMeters, localPositionUpMeters, localPositionSouthMeters, vertexHeightFraction)
//   word 1: (localUnitNormalEast, localUnitNormalUp, localUnitNormalSouth, localAmbientOcclusion)
inline constexpr std::uint32_t archetypeInstanceWordsPerBaseVertex = 2U;

// Dynamic GPU instance record packing: 4 float4 words (64 bytes) per instance.
inline constexpr std::uint32_t archetypeInstanceWordsPerGpuRecord = 4U;

// Smooth distance fade-out bands matched to physical micro-clutter cutoff radii (zero popping).
inline constexpr float archetypeInstanceRockFadeStartDistanceMeters =
    static_cast<float>(engine::terrainArchetypes::microClutterFadeStartDistanceMeters);
inline constexpr float archetypeInstanceRockFadeEndDistanceMeters =
    static_cast<float>(engine::terrainArchetypes::microClutterCutoffDistanceMeters);
inline constexpr float archetypeInstanceVegetationFadeStartDistanceMeters = 70.0f;
inline constexpr float archetypeInstanceVegetationFadeEndDistanceMeters = 130.0f;

// Near-field behind-camera shadow caster gathering radius (covers Cascade 0 & inner Cascade 1).
inline constexpr double archetypeInstanceShadowOnlyGatherRadiusMeters = 48.0;

// Maximum orthographic cascade bounding radius that renders rock shadow casters (Cascades 0 and 1).
inline constexpr float archetypeInstanceMaximumShadowCascadeBoundingRadiusMeters = 450.0f;

// Grow-only GPU instance buffer capacities (64 bytes per record).
inline constexpr std::uint32_t archetypeInstanceInitialRecordCapacity = 4'096U;
inline constexpr std::uint32_t archetypeInstanceMaximumRecordCapacity = 262'144U;

// Upright alignment blends so rocks seat solidly on slopes while vegetation tufts grow mostly skyward.
inline constexpr float archetypeInstanceRockSlopeAlignmentWeight = 0.78f;
inline constexpr float archetypeInstanceVegetationSlopeAlignmentWeight = 0.25f;
inline constexpr float archetypeInstanceMinimumSupportNormalUp = 0.35f;

[[nodiscard]] constexpr std::uint32_t resolveArchetypeInstanceCategoryIndex(std::uint16_t categoryCode) noexcept {
    if (categoryCode < archetypeInstanceCategoryChilledCrustBlock ||
        categoryCode > archetypeInstanceCategoryGroundVegetationTuft) {
        return archetypeInstanceInvalidCategoryIndex;
    }
    return static_cast<std::uint32_t>(categoryCode - archetypeInstanceCategoryChilledCrustBlock);
}

[[nodiscard]] constexpr std::uint16_t resolveArchetypeInstanceCategoryCode(std::uint32_t categoryIndex) noexcept {
    return categoryIndex < archetypeInstanceCategoryCount
               ? static_cast<std::uint16_t>(categoryIndex + archetypeInstanceCategoryChilledCrustBlock)
               : 0U;
}

[[nodiscard]] constexpr bool isArchetypeInstanceDoubleSidedCategory(std::uint16_t categoryCode) noexcept {
    return categoryCode == archetypeInstanceCategoryGroundVegetationTuft;
}

[[nodiscard]] constexpr bool isArchetypeInstanceShadowCasterCategory(std::uint16_t categoryCode) noexcept {
    return resolveArchetypeInstanceCategoryIndex(categoryCode) < archetypeInstanceCategoryCount &&
           !isArchetypeInstanceDoubleSidedCategory(categoryCode);
}

} // namespace derivean::render::archetypeInstances
