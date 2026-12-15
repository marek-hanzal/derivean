#include "SimulationTestSupport.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runColumnMatterTests() {
    using namespace world;
    using namespace world::voronoiSphere;
    int failures = 0;

    constexpr double outerRadiusMeters = 6.0e6;
    constexpr double coreRadiusMeters = 1.0e6;
    constexpr std::uint32_t radialLayerCount = 5U;
    const auto grid = acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, outerRadiusMeters);
    const std::uint32_t columnCount = grid->totalCellCount;
    const std::size_t totalCells = totalColumnCellCount(columnCount, radialLayerCount);

    MaterialFields fields{};
    fields.revision = 1U;
    fields.grid = grid;
    fields.radialLayerCount = radialLayerCount;
    fields.coreInnerRadiusMeters = coreRadiusMeters;
    fields.surfaceRadiusMeters.assign(columnCount, outerRadiusMeters);
    fields.columnIndexByCell.resize(totalCells);
    fields.layerIndexByCell.resize(totalCells);
    fields.innerRadiusMeters.resize(totalCells);
    fields.outerRadiusMeters.resize(totalCells);
    fields.volumeCubicMeters.resize(totalCells);
    fields.centroidMeters.resize(totalCells);
    fields.internalEnergyJoules.assign(totalCells, 1.0e20);
    fields.momentumKilogramMetersPerSecond.assign(totalCells, {});
    fields.componentOffsets.resize(totalCells + 1U);
    fields.components.resize(totalCells);

    fields.columnIndexByCell[0] = centralCoreColumnSentinel;
    fields.layerIndexByCell[0] = 0U;
    fields.innerRadiusMeters[0] = 0.0;
    fields.outerRadiusMeters[0] = coreRadiusMeters;
    fields.volumeCubicMeters[0] = centralCoreVolumeCubicMeters(coreRadiusMeters);
    fields.centroidMeters[0] = {0.0, 0.0, 0.0};
    fields.componentOffsets[0] = 0U;
    fields.components[0] = {2U, 1.0e22};

    const double shellThickness = (outerRadiusMeters - coreRadiusMeters) / static_cast<double>(radialLayerCount);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double solidAngle = grid->cellSolidAnglesSteradians[column];
        for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
            const std::uint32_t cell = columnCellIndex(column, layer, radialLayerCount);
            const double innerRadius = coreRadiusMeters + static_cast<double>(layer) * shellThickness;
            const double outerRadius =
                (layer + 1U == radialLayerCount) ? outerRadiusMeters : (innerRadius + shellThickness);
            fields.columnIndexByCell[cell] = column;
            fields.layerIndexByCell[cell] = layer;
            fields.innerRadiusMeters[cell] = innerRadius;
            fields.outerRadiusMeters[cell] = outerRadius;
            fields.volumeCubicMeters[cell] = columnCellVolumeCubicMeters(solidAngle, innerRadius, outerRadius);
            fields.centroidMeters[cell] =
                scaleVector(grid->cellDirections[column], columnCellCentroidRadiusMeters(innerRadius, outerRadius));
            fields.componentOffsets[cell] = cell;
            fields.components[cell] = {3U, 1.0e20};
        }
    }
    fields.componentOffsets[totalCells] = totalCells;

    const auto matter = makeMatterView(std::move(fields));
    requireSimulationCondition(failures, matter.has_value(), "Voronoi column MatterView validates cleanly");
    if (!matter) {
        return failures;
    }

    const double expectedSphereVolume =
        (4.0 / 3.0) * std::numbers::pi * outerRadiusMeters * outerRadiusMeters * outerRadiusMeters;
    requireSimulationNear(failures, "analytic core + column volume sums to 4/3 pi R^3",
                          (*matter)->reference.totalVolumeCubicMeters, expectedSphereVolume,
                          1.0e-10 * expectedSphereVolume, "m^3");

    const double lateralArea = lateralFaceAreaSquareMeters(0.25, 2.0e6, 4.0e6, 3.0e6, 5.0e6);
    const double expectedLateralArea = 0.5 * 0.25 * (4.0e6 * 4.0e6 - 3.0e6 * 3.0e6);
    requireSimulationNear(failures, "analytic lateral face area", lateralArea, expectedLateralArea, 1.0, "m^2");

    const auto coreHit = queryPoint(**matter, {2.0e5, 0.0, 0.0});
    requireSimulationCondition(failures, coreHit.occupied && coreHit.cellIndex == 0U, "point inside core hits cell 0");

    const auto mantleHit = queryPoint(**matter, {0.0, 3.5e6, 0.0});
    requireSimulationCondition(failures, mantleHit.occupied && mantleHit.cellIndex > 0U && mantleHit.layerIndex == 2U,
                               "point in mid-mantle locates layer 2");

    const auto vacuumHit = queryPoint(**matter, {0.0, 7.0e6, 0.0});
    requireSimulationCondition(failures, !vacuumHit.occupied, "point outside surface reports vacuum");
    return failures;
}

} // namespace derivean::simulation::test
