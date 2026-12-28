#pragma once

#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridHorizonUnit.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

// Single ~2 km stratigraphic subgrid cell anchored to its parent Voronoi column and Lagrangian material origin.
struct StratigraphicSubgridCell {
    std::uint32_t parentColumnIndex = 0U;
    double subcellAreaSquareMeters = 0.0;
    glm::dvec3 worldUnitDirection{0.0, 1.0, 0.0};
    glm::dvec3 lagrangianMaterialOriginDirection{0.0, 1.0, 0.0};
    double referenceElevationMeters = 0.0;
    std::uint32_t activeHorizonCount = 0U;
    std::array<StratigraphicSubgridHorizonUnit, maximumSubgridHorizonsPerCell> horizons{};
};

} // namespace derivean::engine::stratigraphicSubgrid
