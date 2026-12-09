#pragma once

#include "surface-shear-fixture/constant/SurfaceShearFixtureDimensions.hpp"
#include "surface-shear-fixture/schema/SurfaceShearBox.hpp"
#include "surface-shear-fixture/schema/SurfaceShearPlacement.hpp"

#include <array>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline glm::dvec2 readShearFixtureCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) * shearSpecimenWidthMeters;
}

[[nodiscard]] inline std::array<SurfaceShearBox, 2> buildSurfaceShearBoxes(
    const SurfaceShearPlacement& placement, double groundElevationMeters) noexcept {
    const auto makeBox = [](glm::ivec2 minimumCell, glm::ivec2 extentCells, double lowerElevation) {
        return SurfaceShearBox{
            glm::dvec2{minimumCell} * shearSpecimenWidthMeters,
            glm::dvec2{minimumCell + extentCells} * shearSpecimenWidthMeters,
            lowerElevation, lowerElevation + shearSpecimenHeightMeters};
    };
    const auto drivenCell = placement.initialDrivenCell;
    return {
        makeBox(drivenCell + glm::ivec2{placement.carrierOffsetCells - shearCarrierCellCount / 2, 0},
            {shearCarrierCellCount, 1}, groundElevationMeters),
        makeBox(drivenCell + glm::ivec2{placement.specimenOffsetCells, 1 - shearSpecimenCellCount},
            {1, shearSpecimenCellCount}, groundElevationMeters + shearSpecimenHeightMeters),
    };
}

[[nodiscard]] inline bool footprintContains(const SurfaceShearBox& box, glm::dvec2 point) noexcept {
    return point.x >= box.minimumMeters.x && point.x < box.maximumMeters.x &&
        point.y >= box.minimumMeters.y && point.y < box.maximumMeters.y;
}

} // namespace derivean::engine::surfaceExplorer
