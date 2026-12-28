#pragma once

#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridConservationReport.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratigraphicSubgrid {

// Cached full-parent-column conservative disaggregation normalization table for one Voronoi column C:
// stores alpha_{c,u,C} = (M_{c,u,C} * A_C) / sum_{j in closed(C)} w_{c,u}(x_j) A_j across all 7 disjoint channels
// so any regional window or continuous point query inside C evaluates the exact same full-column normalized density
// m_{c,u}(x) = alpha_{c,u,C} * w_{c,u}(x) with zero window-clipping distortion or tile-center dependence.
struct ParentColumnNormalizationScaleTable {
    std::uint32_t parentColumnIndex = 0U;
    std::uint32_t activeHorizonCount = 0U;
    double quadratureSpacingMeters = defaultSubgridCellSpacingMeters;
    double parentColumnAreaSquareMeters = 0.0;
    double parentCharacteristicRadiusMeters = 0.0;
    double parentElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 288.0;
    double crustTemperatureKelvin = 400.0;
    glm::dvec3 columnCenterUnitDirection{0.0, 1.0, 0.0};
    glm::dvec3 lagrangianColumnOriginDirection{0.0, 1.0, 0.0};
    std::array<simulation::columnStratigraphy::StratigraphicHorizonUnit, maximumSubgridHorizonsPerCell>
        clampedParentUnits{};
    std::array<double, maximumSubgridHorizonsPerCell> maficSilicateShares{};
    std::array<std::array<double, 7U>, maximumSubgridHorizonsPerCell> channelScaleFactors{};
    StratigraphicSubgridConservationReport closedColumnAuditReport{};
};

} // namespace derivean::engine::stratigraphicSubgrid
