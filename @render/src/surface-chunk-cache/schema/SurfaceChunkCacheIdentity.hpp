#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceChunkCacheIdentity {
    bool hasRelief = false;
    std::uint64_t baseRevision = 0U;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint64_t landingGeneration = 0U;
    glm::dvec3 explorerUp{};
    glm::dvec3 explorerEast{};
    double radiusMeters = 0.0;

    [[nodiscard]] bool operator==(const SurfaceChunkCacheIdentity&) const noexcept = default;
};

} // namespace derivean::render::world
