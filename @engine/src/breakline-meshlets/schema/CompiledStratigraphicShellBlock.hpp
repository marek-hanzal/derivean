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
    // x: maximumShellRecessionMeters, y: nearTransitionStartMeters (Band A handoff, 3000 m),
    // z: nearTransitionEndMeters, w: farTransitionStartMeters (Band C approach).
    glm::vec4 shellDepthAndTransitionMeters{0.0f, defaultBandAMaximumDistanceMeters,
                                            defaultBandBNearTransitionEndMeters, defaultBandBFarTransitionStartMeters};
    // x: farTransitionEndMeters (60000 m), y: minimumElevationMeters, z: maximumElevationMeters, w: reservedZero.
    glm::vec4 farTransitionAndElevationBoundsMeters{defaultBandBMaximumDistanceMeters, 0.0f, 0.0f, 0.0f};
    std::uint32_t horizonCount = 0U;
    std::uint32_t blockFlags = 0U;
    std::uint32_t reservedPaddingZero = 0U;
    std::uint32_t reservedPaddingOne = 0U;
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
static_assert(offsetof(CompiledStratigraphicShellBlock, reservedPaddingZero) == 56U);
static_assert(offsetof(CompiledStratigraphicShellBlock, reservedPaddingOne) == 60U);
static_assert(offsetof(CompiledStratigraphicShellBlock, cleavageFrame) == 64U);
static_assert(offsetof(CompiledStratigraphicShellBlock, horizons) == 128U);

} // namespace derivean::engine::breaklineMeshlets
