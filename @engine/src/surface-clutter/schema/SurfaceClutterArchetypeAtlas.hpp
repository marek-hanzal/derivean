#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceClutter {

struct SurfaceClutterArchetypeVertex {
    glm::vec3 localPosition{0.0f, 0.0f, 0.0f};
    glm::vec3 localNormal{0.0f, 1.0f, 0.0f};
    // 0.0 at deeply rooted basal underside, 1.0 at upper exposed facets for crisp contact ambient occlusion skirts.
    float basalContactFactor = 1.0f;
};

struct SurfaceClutterArchetypeLevelSlice {
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
    std::uint32_t baseVertex = 0U;
    float boundingRadiusUnit = 1.0f;
    glm::vec3 localHalfExtentsUnit{1.0f, 0.65f, 1.0f};
};

struct SurfaceClutterArchetypeAtlas {
    std::vector<SurfaceClutterArchetypeVertex> vertices;
    std::vector<std::uint16_t> indices;
    std::array<std::array<SurfaceClutterArchetypeLevelSlice, surfaceClutterLevelOfDetailCount>,
               surfaceClutterArchetypeCount>
        slices{};
};

} // namespace derivean::engine::surfaceClutter
