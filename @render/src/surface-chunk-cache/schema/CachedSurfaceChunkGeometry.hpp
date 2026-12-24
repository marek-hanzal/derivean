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
    std::vector<glm::vec4> waterSurfaceWords;
    std::vector<glm::vec4> waterVoxelRoofWords;
    std::vector<glm::vec4> waterWallWords;
    std::uint64_t geometryRevision = 0U;
    std::uint64_t bakedMagmaCrustEpoch = 0U;
    std::uint64_t bakedPatchRevision = 0U;
    std::uint64_t lastUsedFrame = 0U;
    std::size_t estimatedBytes = 0U;
    double transitionStartTimeSeconds = 0.0;
    double transitionDurationSeconds = 0.0;
    double lastTransitionDisplayTimeSeconds = 0.0;
    bool bakedWithNonBlockingFallback = false;
    bool bakedWithMagmaCrust = false;
    bool bakedWithActiveMobileFluid = false;
    bool bakedWithIncandescentLiveBolide = false;
    bool bakedWithIncandescentLiveSeismic = false;
    bool bakedAsHighSpeedHeightfield = false;
    bool waterSurfaceHasDryShorelineVertex = false;
    bool omitOpaqueRoofPass = false;
    bool transitionActive = false;
};

} // namespace derivean::render::world
