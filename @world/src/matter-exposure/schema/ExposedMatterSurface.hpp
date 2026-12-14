#pragma once
#include "material-geometry/schema/SectionInequality.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::world {
struct ExactExposedMatterSurface;

struct ExposedMatterSurface {
    std::uint32_t point;
    SpaceBox planetBounds;
    std::size_t heightAxis;
    double inwardHeight;
    Vector3Double faceOriginMeters;
    SectionInequality heightMeters;
    std::array<SectionInequality, 3> sourceEdges;
    double areaScale;
    std::vector<SpaceBox> coverBounds;
    std::shared_ptr<const ExactExposedMatterSurface> exact;
};
} // namespace derivean::world
