#pragma once

#include "stratigraphic-subgrid/schema/StratigraphicSubgridCell.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridConservationReport.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid {

// Conservative ~2 km stratigraphic inventory disaggregated on demand from a committed PlanetColumns snapshot.
struct StratigraphicInventorySubgrid {
    std::uint32_t gridSide = 0U;
    double cellSpacingMeters = 0.0;
    double planetRadiusMeters = 0.0;
    glm::dvec3 centerOriginDirection{0.0, 1.0, 0.0};
    glm::dvec3 eastUnitDirection{1.0, 0.0, 0.0};
    glm::dvec3 northUnitDirection{0.0, 0.0, 1.0};
    glm::dvec3 radialUpUnitDirection{0.0, 1.0, 0.0};
    std::uint64_t worldSeed = 0U;
    std::uint64_t sourceColumnsRevision = 0U;
    bool isClosedColumnPartition = false;
    std::vector<StratigraphicSubgridCell> cells;
    std::vector<std::uint32_t> representedParentColumns;
    StratigraphicSubgridConservationReport conservationReport{};
};

} // namespace derivean::engine::stratigraphicSubgrid
