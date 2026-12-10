#pragma once

#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "regional-lid-deformation/schema/RegionalLidDeformation.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec4.hpp>
#include <limits>
#include <optional>

namespace derivean::render::world {

[[nodiscard]] inline std::optional<glm::dvec4> projectRegionalLidBounds(
    const engine::surfaceExplorer::RegionalLidDeformation& deformation,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) noexcept {
    using ::derivean::simulation::postImpact::lidDeformationBankWidthMeters;
    if (deformation.firstVolumeCorrectionCubicMetersPerSquareMeter == 0.0 ||
        // The entire streamed chart is within 30 degrees of its origin.
        glm::dot(deformation.up, explorer.up) < 0.5) {
        return std::nullopt;
    }
    const double slope = lidDeformationBankWidthMeters / radiusMeters;
    const double infinity = std::numeric_limits<double>::infinity();
    glm::dvec2 minimum{infinity};
    glm::dvec2 maximum{-infinity};
    for (double across : {-slope, slope}) {
        for (double along : {-0.5 * slope, 0.5 * slope}) {
            const auto corner = deformation.up + across * deformation.east + along * deformation.south;
            const auto chart = radiusMeters / glm::dot(corner, explorer.up) *
                               glm::dvec2(glm::dot(corner, explorer.east), glm::dot(corner, explorer.south));
            minimum = glm::min(minimum, chart);
            maximum = glm::max(maximum, chart);
        }
    }
    return glm::dvec4{minimum, maximum};
}

} // namespace derivean::render::world
