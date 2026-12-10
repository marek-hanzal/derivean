#pragma once

#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <RmlUi/Core/Element.h>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyConvectionPaletteVectorsAndZeroBoundary(
    const simulation::sphere::VoronoiSphereGrid& fineGrid, const render::world::PlanetSurfaceMap& projectedFineMap,
    Rml::Element* rampElement) {
    const auto nanSequentialColor = render::world::surfaceMapColor(std::numeric_limits<double>::quiet_NaN());
    const auto nanDivergingColor = render::world::divergingConvectionColor(std::numeric_limits<double>::quiet_NaN());
    const bool vikPaletteEndpointsMatch =
        std::isfinite(nanSequentialColor.r) && std::isfinite(nanSequentialColor.g) &&
        std::isfinite(nanSequentialColor.b) && std::isfinite(nanDivergingColor.r) &&
        std::isfinite(nanDivergingColor.g) && std::isfinite(nanDivergingColor.b) && rampElement &&
        rampElement->GetNumChildren() == 9 &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(2, 10, 39, 255) &&
        rampElement->GetChild(4)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(246, 245, 244, 255) &&
        rampElement->GetChild(8)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(39, 4, 8, 255);

    bool flowVectorsAlignedWithVelocity = false;
    for (std::size_t cellIndex = 0U; cellIndex < projectedFineMap.tangentVectorsAndStrengths.size(); ++cellIndex) {
        const glm::vec4 arrow = projectedFineMap.tangentVectorsAndStrengths[cellIndex];
        const glm::vec3 velocity = projectedFineMap.mantleHorizontalVelocitiesMetersPerSecond[cellIndex];
        const float speed = glm::length(velocity);
        if (arrow.w > 0.1f && speed > 1.0e-18f) {
            const auto& direction = fineGrid.cellDirections[cellIndex];
            const float normalDot = std::abs(arrow.x * static_cast<float>(direction.coordinateX) +
                                             arrow.y * static_cast<float>(direction.coordinateY) +
                                             arrow.z * static_cast<float>(direction.coordinateZ));
            if (normalDot < 1.0e-3f && glm::dot(glm::vec3{arrow.x, arrow.y, arrow.z}, velocity / speed) > 0.999f) {
                flowVectorsAlignedWithVelocity = true;
                break;
            }
        }
    }

    bool zeroDivergenceBoundaryHighlighted = false;
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid.edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid.edges[edgeIndex];
        const double firstValue = projectedFineMap.mantleConvection.values[edge.firstCellIndex];
        const double secondValue = projectedFineMap.mantleConvection.values[edge.secondCellIndex];
        if (((firstValue > 0.0 && secondValue <= 0.0) || (firstValue <= 0.0 && secondValue > 0.0)) &&
            projectedFineMap.edgeOverlayColorsAndWeights[edgeIndex].w > 0.5f) {
            zeroDivergenceBoundaryHighlighted = true;
            break;
        }
    }

    return vikPaletteEndpointsMatch && flowVectorsAlignedWithVelocity && zeroDivergenceBoundaryHighlighted &&
           projectedFineMap.mantleConvection.minimum < 0.0 && projectedFineMap.mantleConvection.maximum > 0.0 &&
           projectedFineMap.mantleConvection.minimum == -projectedFineMap.mantleConvection.maximum &&
           !projectedFineMap.mantleHorizontalVelocitiesMetersPerSecond.empty();
}

} // namespace derivean::application::test
