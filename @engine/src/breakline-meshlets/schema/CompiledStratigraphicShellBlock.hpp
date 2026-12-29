#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/JointCleavageFrame.hpp"
#include "breakline-meshlets/schema/StratigraphicHorizonRecord.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::engine::breaklineMeshlets {

// GPU-aligned (16-byte std140/std430 compatible) compiled stratigraphic shell profile attached to Band B steep-wall
// meshlets and evaluated identically by Band A analytical contouring and Band B Slang shell raymarching.
struct alignas(16) CompiledStratigraphicShellBlock {
    // x: referenceOriginEastMeters, y: referenceOriginSouthMeters,
    // z: beddingDipGradientEast (meters/meter), w: beddingDipGradientSouth (meters/meter).
    glm::vec4 referenceOriginAndDipGradients{0.0f, 0.0f, 0.0f, 0.0f};
    // x: maximumShellRecessionMeters, y: nearTransitionStartMeters (Band A handoff, 3,072 m),
    // z: nearTransitionEndMeters (3,872 m), w: farTransitionStartMeters (59,536 m).
    glm::vec4 shellDepthAndTransitionMeters{0.0f, defaultBandAMaximumDistanceMeters,
                                            defaultBandBNearTransitionEndMeters, defaultBandBFarTransitionStartMeters};
    // x: farTransitionEndMeters (65,536 m), y: minimumElevationMeters, z: maximumElevationMeters, w: reservedZero.
    glm::vec4 farTransitionAndElevationBoundsMeters{defaultBandBMaximumDistanceMeters, 0.0f, 0.0f, 0.0f};
    std::uint32_t horizonCount = 0U;
    std::uint32_t blockFlags = 0U;
    // Planet-fixed fractional joint phase offsets [0..1) evaluated at referenceOriginAndDipGradients.xy.
    float primaryJointAnchorPhaseOffset = 0.0f;
    float secondaryJointAnchorPhaseOffset = 0.0f;
    JointCleavageFrame cleavageFrame{};
    std::array<StratigraphicHorizonRecord, maximumStratigraphicShellHorizons> horizons{};
};

static_assert(sizeof(CompiledStratigraphicShellBlock) == 896U);
static_assert(alignof(CompiledStratigraphicShellBlock) == 16U);
static_assert(offsetof(CompiledStratigraphicShellBlock, referenceOriginAndDipGradients) == 0U);
static_assert(offsetof(CompiledStratigraphicShellBlock, shellDepthAndTransitionMeters) == 16U);
static_assert(offsetof(CompiledStratigraphicShellBlock, farTransitionAndElevationBoundsMeters) == 32U);
static_assert(offsetof(CompiledStratigraphicShellBlock, horizonCount) == 48U);
static_assert(offsetof(CompiledStratigraphicShellBlock, blockFlags) == 52U);
static_assert(offsetof(CompiledStratigraphicShellBlock, primaryJointAnchorPhaseOffset) == 56U);
static_assert(offsetof(CompiledStratigraphicShellBlock, secondaryJointAnchorPhaseOffset) == 60U);
static_assert(offsetof(CompiledStratigraphicShellBlock, cleavageFrame) == 64U);
static_assert(offsetof(CompiledStratigraphicShellBlock, horizons) == 128U);

} // namespace derivean::engine::breaklineMeshlets
