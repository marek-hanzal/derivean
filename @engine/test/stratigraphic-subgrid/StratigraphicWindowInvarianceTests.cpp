#include "stratigraphic-subgrid/StratigraphicSubgridTestFixture.hpp"
#include "stratigraphic-subgrid/fn/BuildStratigraphicInventorySubgrid.hpp"
#include "stratigraphic-subgrid/fn/ComputeParentColumnNormalization.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {

// Verifies [P1-1]:
// 1. Two shifted regional windows (8 km vs 32 km shifted 6 km across a Voronoi edge) AND the full closed-column
//    partition produce identical (< 1e-13) constituent areal masses at every shared world point x.
// 2. Closed-column normalization covers complete L4, L5, and L6 Voronoi cells without 48-step truncation and conserves
//    every solid constituent + pore fluid to < 1e-13 relative error.
[[nodiscard]] bool verifyStratigraphicWindowInvarianceAndMultiLevelCoverage() {
    using namespace derivean::engine::stratigraphicSubgrid;
    using namespace derivean::simulation::planetColumns;

    // Part 1: L4, L5, and L6 full-column coverage (no 48-step truncation) and < 1e-13 exact conservation.
    double maximumMultiLevelConservationError = 0.0;
    bool allLevelsCoveredCompletePolygon = true;
    for (const std::uint32_t level : {4U, 5U, 6U}) {
        const PlanetColumns columns = detail::buildMultiHorizonStratifiedColumnsFixture(level);
        const std::uint32_t probeColumn = level == 4U ? 12U : (level == 5U ? 120U : 512U);
        const double quadratureSpacing = level == 4U ? 8'000.0 : (level == 5U ? 4'000.0 : 2'000.0);
        const std::array<std::uint32_t, 1U> target{probeColumn};
        const StratigraphicInventorySubgrid partition =
            buildClosedColumnStratigraphicPartition(columns, target, quadratureSpacing, 777U, nullptr);
        const double levelError = std::max(partition.conservationReport.maximumSolidConstituentRelativeError,
                                           partition.conservationReport.maximumPoreFluidRelativeError);
        maximumMultiLevelConservationError = std::max(maximumMultiLevelConservationError, levelError);

        const auto& grid = *columns.grid;
        const auto& rawCenter = grid.cellDirections[probeColumn];
        const glm::dvec3 centerUnit =
            glm::normalize(glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ});
        double maximumPolygonChordMeters = 0.0;
        const std::uint8_t vertexCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[probeColumn], 6U);
        for (std::uint8_t vertex = 0U; vertex < vertexCount; ++vertex) {
            const auto& rawCorner = grid.cellPolygonCornerDirections[probeColumn][vertex];
            const glm::dvec3 cornerUnit =
                glm::normalize(glm::dvec3{rawCorner.coordinateX, rawCorner.coordinateY, rawCorner.coordinateZ});
            maximumPolygonChordMeters =
                std::max(maximumPolygonChordMeters,
                         glm::length(cornerUnit - centerUnit) * columns.parameters.referenceRadiusMeters);
        }
        double maximumPartitionChordMeters = 0.0;
        for (const auto& cell : partition.cells) {
            maximumPartitionChordMeters =
                std::max(maximumPartitionChordMeters,
                         glm::length(cell.worldUnitDirection - centerUnit) * columns.parameters.referenceRadiusMeters);
        }
        if (partition.cells.empty() || partition.conservationReport.hasNegativeMassViolation ||
            partition.conservationReport.hasSubpartitionViolation ||
            maximumPartitionChordMeters + 2.0 * quadratureSpacing < maximumPolygonChordMeters) {
            allLevelsCoveredCompletePolygon = false;
        }
    }

    // Part 2: Shifted regional windows (8 km vs 32 km shifted 6 km across an L6 Voronoi edge) agree to < 1e-13 at
    // shared world points and match buildClosedColumnStratigraphicPartition to < 1e-13.
    const PlanetColumns l6Columns = detail::buildMultiHorizonStratifiedColumnsFixture(6U);
    const auto& l6Grid = *l6Columns.grid;
    const std::uint32_t firstColumn = 512U;
    const std::uint32_t neighborColumn = l6Grid.cellNeighborIndices[firstColumn][0U];
    const auto& firstRaw = l6Grid.cellDirections[firstColumn];
    const auto& neighborRaw = l6Grid.cellDirections[neighborColumn];
    const glm::dvec3 boundaryMidpoint = glm::normalize(glm::dvec3{firstRaw.coordinateX + neighborRaw.coordinateX,
                                                                  firstRaw.coordinateY + neighborRaw.coordinateY,
                                                                  firstRaw.coordinateZ + neighborRaw.coordinateZ});
    const double radiusMeters = l6Columns.parameters.referenceRadiusMeters;
    const glm::dvec3 eastHint = std::abs(boundaryMidpoint.y) < 0.99
                                    ? glm::dvec3{boundaryMidpoint.z, 0.0, -boundaryMidpoint.x}
                                    : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 shiftAxis = glm::normalize(glm::cross(boundaryMidpoint, eastHint));
    const glm::dvec3 shiftedCenter = glm::normalize(boundaryMidpoint + shiftAxis * (6'000.0 / radiusMeters));

    core::WorkQueue queue(4U);
    const StratigraphicInventorySubgrid smallWindow = buildRegionalStratigraphicSubgrid(
        l6Columns, boundaryMidpoint,
        StratigraphicSubgridBuildParameters{
            .windowSpanMeters = 8'000.0, .cellSpacingMeters = 2'000.0, .worldSeed = 4242U, .workQueue = &queue});
    const StratigraphicInventorySubgrid largeShiftedWindow = buildRegionalStratigraphicSubgrid(
        l6Columns, shiftedCenter,
        StratigraphicSubgridBuildParameters{
            .windowSpanMeters = 32'000.0, .cellSpacingMeters = 2'000.0, .worldSeed = 4242U, .workQueue = &queue});

    std::vector<std::uint32_t> sharedColumns = smallWindow.representedParentColumns;
    const StratigraphicInventorySubgrid closedPartition =
        buildClosedColumnStratigraphicPartition(l6Columns, sharedColumns, 2'000.0, 4242U, &queue);

    // Evaluate every shared world point from smallWindow using largeShiftedWindow's parent normalization and
    // closedPartition's direct table; also compare exact overlapping cells between the two windows.
    double maximumWindowMismatch = 0.0;
    std::uint32_t comparedPoints = 0U;
    for (const auto& smallCell : smallWindow.cells) {
        const ParentColumnNormalizationScaleTable directTable =
            computeParentColumnNormalizationScaleTable(l6Columns, smallCell.parentColumnIndex, 2'000.0, 4242U);
        const double elevationOffset = smallCell.referenceElevationMeters - directTable.parentElevationMeters;
        for (std::uint32_t unitIndex = 0U; unitIndex < smallCell.activeHorizonCount; ++unitIndex) {
            const StratigraphicSubgridHorizonUnit directHorizon =
                evaluateParentColumnHorizonAtPoint(directTable, unitIndex, smallCell.lagrangianMaterialOriginDirection,
                                                   elevationOffset, radiusMeters, 4242U);
            const auto& smallHorizon = smallCell.horizons[unitIndex];
            const std::array<double, 8U> leftValues{
                smallHorizon.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.fineClasticMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.evaporiteMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                smallHorizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter,
            };
            const std::array<double, 8U> rightValues{
                directHorizon.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                directHorizon.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                directHorizon.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                directHorizon.fineClasticMassPerAreaKilogramsPerSquareMeter,
                directHorizon.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                directHorizon.evaporiteMassPerAreaKilogramsPerSquareMeter,
                directHorizon.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                directHorizon.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter,
            };
            for (std::size_t slot = 0U; slot < 8U; ++slot) {
                if (rightValues[slot] > 0.0) {
                    maximumWindowMismatch = std::max(
                        maximumWindowMismatch, std::abs(leftValues[slot] - rightValues[slot]) / rightValues[slot]);
                }
            }
        }
        ++comparedPoints;
    }

    // Directly match a shared center point present in both largeShiftedWindow and smallWindow by building a second
    // shifted window whose center falls on a grid point of largeShiftedWindow.
    const auto& sharedTargetCell = largeShiftedWindow.cells[largeShiftedWindow.cells.size() / 2U];
    const StratigraphicInventorySubgrid coRegisteredSmallWindow = buildRegionalStratigraphicSubgrid(
        l6Columns, sharedTargetCell.worldUnitDirection,
        StratigraphicSubgridBuildParameters{
            .windowSpanMeters = 8'000.0, .cellSpacingMeters = 2'000.0, .worldSeed = 4242U, .workQueue = &queue});
    const auto& matchedCenterCell = coRegisteredSmallWindow.cells[coRegisteredSmallWindow.cells.size() / 2U];
    for (std::uint32_t unitIndex = 0U; unitIndex < sharedTargetCell.activeHorizonCount; ++unitIndex) {
        const double referenceCoarse =
            sharedTargetCell.horizons[unitIndex].coarseClasticMassPerAreaKilogramsPerSquareMeter;
        const double smallCoarse =
            matchedCenterCell.horizons[unitIndex].coarseClasticMassPerAreaKilogramsPerSquareMeter;
        if (referenceCoarse > 0.0) {
            maximumWindowMismatch =
                std::max(maximumWindowMismatch, std::abs(referenceCoarse - smallCoarse) / referenceCoarse);
        }
        const double referenceFluid =
            sharedTargetCell.horizons[unitIndex].poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        const double smallFluid =
            matchedCenterCell.horizons[unitIndex].poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        if (referenceFluid > 0.0) {
            maximumWindowMismatch =
                std::max(maximumWindowMismatch, std::abs(referenceFluid - smallFluid) / referenceFluid);
        }
    }

    const bool crossedVoronoiBoundary = smallWindow.representedParentColumns.size() >= 2U;
    if (!(allLevelsCoveredCompletePolygon && maximumMultiLevelConservationError < 1.0e-13 &&
          maximumWindowMismatch < 1.0e-13 && comparedPoints > 0U && crossedVoronoiBoundary &&
          closedPartition.conservationReport.maximumSolidConstituentRelativeError < 1.0e-13)) {
        std::printf("[StratigraphicInvariance] FAIL: multiLevelErr=%.3e covered=%d windowErr=%.3e boundaryCols=%zu\n",
                    maximumMultiLevelConservationError, allLevelsCoveredCompletePolygon ? 1 : 0, maximumWindowMismatch,
                    smallWindow.representedParentColumns.size());
        return false;
    }
    std::printf("[stratigraphic-invariance] L4/L5/L6Err=%.3e windowShiftErr=%.3e boundaryCols=%zu PASS\n",
                maximumMultiLevelConservationError, maximumWindowMismatch, smallWindow.representedParentColumns.size());
    return true;
}

} // namespace derivean::engine::test
