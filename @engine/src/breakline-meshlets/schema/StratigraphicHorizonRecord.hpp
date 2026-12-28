#pragma once

#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::engine::breaklineMeshlets {

// One 16-byte aligned authoritative stratigraphic horizon entry shared identically between CPU Band A analytical
// contouring, CPU Band B meshlet compilation, and Slang Band B stratigraphic shell raymarching (Policarpo, Oliveira,
// and Comba 2005; docs/credits.md).
struct alignas(16) StratigraphicHorizonRecord {
    // x: bottomElevationMeters, y: topElevationMeters, z: recessionOffsetMeters, w: cementationFraction [0..1].
    glm::vec4 elevationRecessionAndCementation{0.0f, 0.0f, 0.0f, 0.5f};
    // x: dryAlbedoRed, y: dryAlbedoGreen, z: dryAlbedoBlue, w: surfaceRoughness [0.05..0.99].
    glm::vec4 dryReflectanceAndRoughness{0.4f, 0.4f, 0.4f, 0.85f};
    // x: wetDarkeningFactor [0..1], y: poreSaturationFraction [0..1], z: brittleDamageFraction [0..1],
    // w: beddingPartingSharpness [0..1].
    glm::vec4 wetnessDamageAndSharpness{0.55f, 0.0f, 0.0f, 0.5f};
};

static_assert(sizeof(StratigraphicHorizonRecord) == 48U);
static_assert(alignof(StratigraphicHorizonRecord) == 16U);
static_assert(offsetof(StratigraphicHorizonRecord, elevationRecessionAndCementation) == 0U);
static_assert(offsetof(StratigraphicHorizonRecord, dryReflectanceAndRoughness) == 16U);
static_assert(offsetof(StratigraphicHorizonRecord, wetnessDamageAndSharpness) == 32U);

} // namespace derivean::engine::breaklineMeshlets
