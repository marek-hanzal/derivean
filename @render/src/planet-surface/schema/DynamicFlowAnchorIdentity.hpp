#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct DynamicFlowAnchorIdentity {
    glm::dvec3 centerDirectionUnit{};
    glm::dvec3 eastAxisUnit{};
    glm::dvec3 southAxisUnit{};
    double planetRadiusMeters = 0.0;
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 0.0;
    double halfExtentMeters = 0.0;
    double edgeBlendMarginMeters = 0.0;

    [[nodiscard]] bool operator==(const DynamicFlowAnchorIdentity&) const noexcept = default;
};

} // namespace derivean::render::world
