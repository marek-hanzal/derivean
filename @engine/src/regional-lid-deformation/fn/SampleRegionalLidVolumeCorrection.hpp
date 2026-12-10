#pragma once

#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "regional-lid-deformation/schema/RegionalLidDeformation.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double sampleRegionalLidVolumeCorrection(const RegionalLidDeformation& deformation,
                                                              std::size_t region, glm::dvec3 direction,
                                                              double radiusMeters) noexcept {
    using ::derivean::simulation::postImpact::lidDeformationBankWidthMeters;
    const double up = glm::dot(direction, deformation.up);
    if (up <= 0.0 || (region != deformation.firstRegion && region != deformation.secondRegion)) {
        return 0.0;
    }
    const double metersPerProjection = radiusMeters / up;
    const double east = metersPerProjection * glm::dot(direction, deformation.east);
    const double south = metersPerProjection * glm::dot(direction, deformation.south);
    const double acrossWeight = std::max(0.0, 1.0 - std::abs(east) / lidDeformationBankWidthMeters);
    const double alongWeight = std::max(0.0, 1.0 - 2.0 * std::abs(south) / lidDeformationBankWidthMeters);
    const double sign = region == deformation.firstRegion ? 1.0 : -1.0;
    return sign * deformation.firstVolumeCorrectionCubicMetersPerSquareMeter * acrossWeight * alongWeight;
}

} // namespace derivean::engine::surfaceExplorer
