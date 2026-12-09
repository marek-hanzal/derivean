#pragma once

#include "surface-shear-fixture/constant/SurfaceShearFixtureDimensions.hpp"
#include "surface-shear-fixture/schema/SurfaceShearBox.hpp"
#include "surface-shear-fixture/schema/SurfaceShearPlacement.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::array<SurfaceShearBox, 2> buildSurfaceShearBoxes(
    const SurfaceShearPlacement& placement, double groundElevationMeters) noexcept {
    const auto buildBox = [&](double position, double length, double lowerElevation) {
        const glm::dvec2 center = placement.originMeters + glm::dvec2{position, 0.0};
        const glm::dvec2 halfExtent{0.5 * length, 0.5 * shearSpecimenWidthMeters};
        return SurfaceShearBox{center - halfExtent, center + halfExtent, lowerElevation, lowerElevation + shearSpecimenHeightMeters};
    };
    return {buildBox(placement.carrierDisplacementMeters, shearCarrierLengthMeters, groundElevationMeters),
        buildBox(placement.specimenDisplacementMeters, shearSpecimenWidthMeters, groundElevationMeters + shearSpecimenHeightMeters)};
}

[[nodiscard]] inline bool footprintContains(const SurfaceShearBox& box, glm::dvec2 point) noexcept {
    return point.x >= box.minimumMeters.x && point.x < box.maximumMeters.x &&
        point.y >= box.minimumMeters.y && point.y < box.maximumMeters.y;
}

} // namespace derivean::engine::surfaceExplorer
