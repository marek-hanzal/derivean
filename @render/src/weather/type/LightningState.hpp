#pragma once

#include "game/type/Frame.hpp"
#include "sky/type/CelestialFX.hpp"

#include <glm/glm.hpp>

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::render {

// 112 segments * 32 B = 3,584 B (+ 80 B header = 3,664 B < 4,096 B Metal push uniform limit).
inline constexpr uint32_t MaxLightningSegmentsGpu = 112;

struct alignas(16) LightningSegGpu {
    glm::vec4 aAndWidth{}; // xyz = render-space start (m), w = half-width (m)
    glm::vec4 bAndGlow{};  // xyz = render-space end (m),   w = HDR brightness scale
};

struct BoltSegmentWorld {
    glm::dvec3 a{};
    glm::dvec3 b{};
    float width{};
    float glow{};
};

struct ActiveLightningBolt {
    std::vector<BoltSegmentWorld> segments;
    glm::dvec3 midWorld{};
    float age{};
    float duration{0.58f};
    float intensity{1.0f};
    int strokes{2};
    bool sheetOnly{false};
};

struct LightningFieldState {
    std::vector<ActiveLightningBolt> bolts;
};

struct LightningFrameOutput {
    std::array<LightningSegGpu, MaxLightningSegmentsGpu> segments{};
    uint32_t segmentCount{};
    glm::vec4 cloudFlashPos{0.0f}; // xyz = render-space flash center, w = strength
    float fogFlash{};              // 0..1.4 mist/rain illumination pulse
    std::optional<TransientSkyLight> groundFlash;
};

// Deterministically builds fractal branched Lichtenberg discharge segments from an authoritative engine bolt.
void buildFractalBolt(const derivean::LightningBolt& bolt, std::vector<BoltSegmentWorld>& out, uint32_t maxSegments);

// Ingests new engine lightning bolts, steps smooth multi-stroke plasma afterglow, and emits render + lighting outputs.
LightningFrameOutput stepLightning(LightningFieldState& state, const derivean::Frame& frame,
                                   const std::array<double, 3>& renderOrigin, float dt);

} // namespace derivean::render
