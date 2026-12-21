#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

enum class SurfaceChunkRoofKind : std::uint8_t {
    Uniform,
    Transition,
    Mixed,
    Heightfield,
};

struct CachedSurfaceChunkGeometry {
    SurfaceChunkRoofKind roofKind = SurfaceChunkRoofKind::Uniform;
    std::array<glm::vec4, 2U> uniformRoofWords{};
    std::vector<glm::vec4> mixedRoofWords;
    std::vector<glm::vec4> heightfieldRoofWords;
    std::vector<glm::vec4> transitionSourceHeightfieldWords;
    std::vector<glm::vec4> transitionTargetHeightfieldWords;
    std::vector<glm::vec4> gapWords;
    std::vector<glm::vec4> wallWords;
    std::vector<std::uint64_t> touchedCascadeTileKeys;
    std::uint64_t bakedCascadeVersion = 0U;
    std::uint64_t bakedCascadePresenceHash = 0U;
    std::uint64_t bakedMagmaCrustEpoch = 0U;
    std::uint64_t lastUsedFrame = 0U;
    std::size_t estimatedBytes = 0U;
    double transitionStartTimeSeconds = 0.0;
    double transitionDurationSeconds = 0.0;
    double lastTransitionDisplayTimeSeconds = 0.0;
    // Set when high-speed non-blocking baking observed a cold Stage A/B cascade tile so the cache self-heals.
    bool bakedWithNonBlockingFallback = false;
    bool observedInconsistentCascadeDuringBake = false;
    bool bakedWithMagmaCrust = false;
    bool bakedWithIncandescentLiveBolide = false;
    bool bakedWithIncandescentLiveSeismic = false;
    bool transitionActive = false;
};

} // namespace derivean::render::world
