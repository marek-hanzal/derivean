#pragma once

#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Per-player invalidation tracking state for the companion Jolt open-liquid-water surface collision body paired with
// 3D volumetric terrain collision.
struct VolumetricWaterSurfaceCollisionState {
    glm::ivec2 centerBrickHorizontalCoordinates{0, 0};
    const PlanetarySurfaceRelief* planetaryCells = nullptr;
    std::uint64_t baseRevision = 0U;
    std::uint64_t localFlowRevision = 0U;
    std::uint64_t localFlowAnchorSignature = 0U;
    std::uint64_t liveBolideLedgerRevision = 0U;
    std::uint64_t liveSeismicLedgerRevision = 0U;
    std::uint64_t liveBolideGeometrySignature = 0U;
    std::uint64_t liveSeismicGeometrySignature = 0U;
    bool localFlowAffectsSolidCollision = false;
    bool patchTouchedLiveBolideEdits = false;
    bool patchTouchedLiveSeismicEdits = false;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool active = false;
    bool valid = false;
};

} // namespace derivean::engine::surfaceExplorer
