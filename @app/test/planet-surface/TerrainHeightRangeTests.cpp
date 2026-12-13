#include "TerrainHeightRangeTests.hpp"

#include "SurfaceTestGrid.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-terrain-range/fn/TerrainHeightRange.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"

#include <array>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace engine::surfaceExplorer;
using render::world::RegionalSurfaceGeometry;
constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;

world::Vector3Double direction(double east, double south) {
    return world::normalizeVector({east, radiusMeters, south});
}

auto rectangle(double left, double right, double north, double south) {
    return std::array{direction(left, north), direction(right, north), direction(left, south), direction(right, south)};
}

RegionalSurfaceGeometry geometryFor(const SurfaceRelief& relief, glm::vec4 chunk,
                                    const SurfaceExplorer& explorer = {}) {
    RegionalSurfaceGeometry geometry;
    render::world::PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, std::array{chunk}, explorer, radiusMeters, &relief);
    return geometry;
}

std::shared_ptr<world::Terrain> controlledPatches(const world::WorldGrid& grid) {
    auto terrain = std::make_shared<world::Terrain>();
    terrain->radiusMeters = radiusMeters;
    terrain->offsets.resize(grid.totalCellCount + 1);
    terrain->base.panelWidth = grid.panelWidth;
    terrain->base.patches.resize(grid.totalCellCount);
    return terrain;
}

bool checkSlopingPatches(const world::WorldGrid& grid) {
    auto terrain = controlledPatches(grid);
    // The rectangle crosses the horizontal centre line only.
    for (unsigned panel = 0; panel < world::centerBlock; ++panel) {
        const auto cell = world::surfaceIndex(grid.panelWidth, panel, 1, 2);
        auto& patch = terrain->base.patches[cell];
        patch.cornerThicknessMeters = {6., -19., -8., 21.};
        patch.correctionMeters = panel % 2 == 0 ? 13. : -13.;
        const auto point = [&](double column, double row) {
            return world::panelDirection(panel, 1.625 + column * 0.25, 2.125 + row * 0.625, grid.panelWidth);
        };
        std::uint32_t owner{};
        const std::array corners{point(0., 0.), point(0., 1.), point(1., 0.), point(1., 1.)};
        const auto range = world::terrainHeightRange(*terrain, corners, owner);
        if (!range || owner != cell) {
            return false;
        }
        for (unsigned row = 0; row <= 10; ++row) {
            for (unsigned column = 0; column <= 10; ++column) {
                const auto ray = point(0.1 * column, 0.1 * row);
                const double height = world::terrainColumn(*terrain, ray).surfaceHeightMeters;
                if (!(range->minimumHeightMeters <= height && height <= range->maximumHeightMeters)) {
                    std::fprintf(stderr, "[tile] panel %u sample %u,%u: %.12f m outside [%.12f, %.12f] m\n", panel,
                                 column, row, height, range->minimumHeightMeters, range->maximumHeightMeters);
                    return false;
                }
            }
        }
        patch.cornerThicknessMeters.fill(radiusMeters / 32.);
        if (world::terrainHeightRange(*terrain, corners, owner)) {
            return false;
        }
    }
    return true;
}

bool checkInteriorExtremum(SurfaceRelief& relief) {
    auto& planetary = *relief.planetaryCells;
    const auto& grid = *planetary.grid;
    const auto cell = world::locateSurfaceCell(grid, direction(0., 0.));
    // The padded corners round to zero while the centre of the signed bubble is a full layer away.
    constexpr float halfEdge = 131072.f;
    constexpr double extent = 1.25 * halfEdge;
    const auto corners = rectangle(-extent, extent, -extent, extent);
    std::uint32_t owner{};
    for (double correction : {0.07, -0.07}) {
        auto terrain = controlledPatches(grid);
        terrain->base.patches[cell].correctionMeters = correction;
        planetary.terrain = terrain;
        const auto range = world::terrainHeightRange(*terrain, corners, owner);
        if (!range || owner != cell) {
            return false;
        }
        for (auto corner : corners) {
            if (quantizeSurfaceColumn(world::terrainColumn(*terrain, corner)).topLayer != 0) {
                return false;
            }
        }
        const auto center = world::terrainColumn(*terrain, direction(0., 0.));
        const auto geometry = geometryFor(relief, {-halfEdge, -halfEdge, 2 * halfEdge, 0.f});
        if (center.surfaceHeightMeters < range->minimumHeightMeters ||
            center.surfaceHeightMeters > range->maximumHeightMeters || geometry.mixedChunkCount != 1 ||
            geometry.wallCount == 0) {
            std::fprintf(stderr, "[tile] correction %.3f m, centre %.12f m outside [%.12f, %.12f] m or lost relief\n",
                         correction, center.surfaceHeightMeters, range->minimumHeightMeters,
                         range->maximumHeightMeters);
            return false;
        }
    }
    return true;
}

bool checkRiftAndBorder(SurfaceRelief& relief) {
    auto& planetary = *relief.planetaryCells;
    const world::MaterialFrame frame{
        .originMeters = {0., radiusMeters, 0.},
        .axes = {{{1., 0., 0.}, {0., 0., -1.}, {0., 1., 0.}}},
    };
    const world::TerrainRift rift{4U, frame, 5., 0.25, 0.75, 2., 0.25, 0.71875};
    planetary.terrain = world::buildTerrain(*planetary.grid, {}, {rift});
    if (!planetary.terrain) {
        return false;
    }
    const auto& terrain = *planetary.terrain;
    std::uint32_t owner{};
    const auto crossing = geometryFor(relief, {-1.f, -1.f, 2.f, 0.f});
    if (world::terrainHeightRange(terrain, rectangle(-1.25, 1.25, -1.25, 1.25), owner) ||
        owner != world::locateSurfaceCell(*planetary.grid, direction(0., 0.)) || crossing.mixedChunkCount != 1 ||
        crossing.gapCount == 0 || crossing.wallCount == 0) {
        return false;
    }
    for (double sign : {-1., 1.}) {
        // Either transverse or along-strike separation alone suffices.
        if (!world::terrainHeightRange(terrain, rectangle(sign * 2., sign * 4., -1., 1.), owner) ||
            !world::terrainHeightRange(terrain, rectangle(-1., 1., sign * 6., sign * 8.), owner)) {
            return false;
        }
    }
    // The flank stops 31.25 mm short of the east edge. Only the neighbouring
    // columns, on both same-size and 2:1 lattices, see the higher rock.
    if (!world::terrainHeightRange(terrain, rectangle(-3., -1., -1., 1.), owner) ||
        world::terrainHeightRange(terrain, rectangle(-3.25, -0.75, -1.25, 1.25), owner)) {
        return false;
    }
    for (float flags : {0.f, static_cast<float>(eastCoarseEdge)}) {
        const auto edge = geometryFor(relief, {-3.f, -1.f, 2.f, flags});
        if (edge.chunkCount != 1 || edge.gapCount != 0 || edge.wallCount != cellsPerSurfaceChunkSide) {
            std::fprintf(stderr, "[tile] east flags %.0f: %u walls, expected %u\n", flags, edge.wallCount,
                         cellsPerSurfaceChunkSide);
            return false;
        }
    }
    return true;
}

bool checkRoundingAndSeam(SurfaceRelief& relief) {
    auto& planetary = *relief.planetaryCells;
    const auto& grid = *planetary.grid;
    const auto corners = rectangle(-1.25, 1.25, -1.25, 1.25);
    std::uint32_t owner{};
    for (const double sign : {-1., 1.}) {
        for (const double offset : {-0.001, 0., 0.001}) {
            const double elevation = sign * (0.5 * surfaceVoxelHeightMeters + offset);
            const std::vector<double> heights(grid.totalCellCount, elevation);
            planetary.terrain = world::buildTerrain(grid, heights, {});
            if (!planetary.terrain) {
                return false;
            }
            const auto& terrain = *planetary.terrain;
            const auto range = world::terrainHeightRange(terrain, corners, owner);
            if (!range) {
                return false;
            }
            const bool sameLayer = makeSurfaceVoxelColumn(range->minimumHeightMeters) ==
                                   makeSurfaceVoxelColumn(range->maximumHeightMeters);
            const auto expected = quantizeSurfaceColumn(world::terrainColumn(terrain, direction(0., 0.)));
            const auto geometry = geometryFor(relief, {-1.f, -1.f, 2.f, 0.f});
            if (sameLayer != (offset != 0.) || geometry.chunkCount != 1 || geometry.wallCount != 0 ||
                geometry.drawWords[1].x != surfaceVoxelColumnElevationMeters(expected)) {
                std::fprintf(stderr, "[tile] %.6f m, range [%.12f, %.12f] m, expected layer %d\n", elevation,
                             range->minimumHeightMeters, range->maximumHeightMeters, expected.topLayer);
                return false;
            }
        }
    }

    const auto seam = panelSeam(grid);
    const auto start = grid.cellDirections[seam.firstCellIndex];
    const auto end = grid.cellDirections[seam.secondCellIndex];
    const auto middle = world::normalizeVector(world::addVectors(start, end));
    const auto player = placeSurfaceExplorer({middle.coordinateX, middle.coordinateY, middle.coordinateZ});
    planetary.cellSurfaceTemperaturesKelvin.resize(grid.totalCellCount, 300.f);
    planetary.cellSurfaceTemperaturesKelvin[seam.firstCellIndex] = 500.f;
    planetary.isUniformTemperature = false;
    const auto geometry = geometryFor(relief, {-1.f, -1.f, 2.f, 0.f}, player);
    return !world::terrainHeightRange(*planetary.terrain, {start, seam.startDirection, end, seam.endDirection},
                                      owner) &&
           owner == grid.totalCellCount &&
           !world::terrainHeightRange(*planetary.terrain, {start, middle, middle, start}, owner) &&
           owner == seam.firstCellIndex && geometry.mixedChunkCount == 1 && geometry.wallCount == 0;
}

} // namespace

bool verifyTerrainHeightRanges() {
    SurfaceRelief relief{.planetaryCells = buildPlanetarySurfaceRelief(buildSurfaceTestGrid(radiusMeters))};
    relief.planetaryCells->isUniformElevation = false;
    return checkSlopingPatches(*relief.planetaryCells->grid) && checkInteriorExtremum(relief) &&
           checkRiftAndBorder(relief) && checkRoundingAndSeam(relief);
}

} // namespace derivean::application::test
