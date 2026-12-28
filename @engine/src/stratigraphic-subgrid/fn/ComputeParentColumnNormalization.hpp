#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "stratigraphic-subgrid/schema/ParentColumnNormalizationScaleTable.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridCell.hpp"
#include "stratigraphic-subgrid/schema/StratigraphicSubgridHorizonUnit.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::stratigraphicSubgrid {

// Evaluates one conservatively disaggregated horizon unit at lagrangianSubcellDirection using a precomputed
// full-parent-column normalization table alpha_{c,u,C}, guaranteeing coarse + fine <= mafic + felsic.
[[nodiscard]] StratigraphicSubgridHorizonUnit evaluateParentColumnHorizonAtPoint(
    const ParentColumnNormalizationScaleTable& scaleTable, std::uint32_t unitIndex,
    const glm::dvec3& lagrangianSubcellDirection, double localElevationOffsetMeters, double planetRadiusMeters,
    std::uint64_t worldSeed, bool* outSubpartitionViolation = nullptr) noexcept;

// Computes the exact full-parent-column normalization table alpha_{c,u,C} over the complete Voronoi cell C
// (unbounded by any fixed step cap, covering L4, L5, and L6 columns cleanly) and optionally emits the closed-area
// partition cells. Exact per-constituent mass conservation (< 1e-13) is audited on closedColumnAuditReport.
[[nodiscard]] ParentColumnNormalizationScaleTable computeParentColumnNormalizationScaleTable(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t parentColumnIndex,
    double targetQuadratureSpacingMeters, std::uint64_t worldSeed,
    std::vector<StratigraphicSubgridCell>* outClosedPartitionCells = nullptr);

} // namespace derivean::engine::stratigraphicSubgrid
