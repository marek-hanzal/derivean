#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceChunkCacheIdentity {
    bool hasRelief = false;
    std::uint64_t baseRevision = 0U;
    glm::dvec3 explorerUp{};
    glm::dvec3 explorerEast{};
    double radiusMeters = 0.0;

    [[nodiscard]] bool operator==(const SurfaceChunkCacheIdentity&) const noexcept = default;
};

} // namespace derivean::render::world
