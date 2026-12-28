#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Single deterministic site residing on the planet-anchored 3D spherical shell lattice.
struct StructuralShellSite {
    glm::dvec3 positionMeters{0.0, 0.0, 0.0};
    glm::dvec3 originUnitDirection{0.0, 1.0, 0.0};
    std::int64_t cellIndexX = 0;
    std::int64_t cellIndexY = 0;
    std::int64_t cellIndexZ = 0;
    std::uint64_t deterministicHashBits = 0U;
    bool isOnSphericalShell = false;
};

} // namespace derivean::engine::brittleDiscontinuity
