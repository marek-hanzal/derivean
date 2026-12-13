#include "world-terrain/fn/BuildTerrain.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-terrain-balance/fn/RiftTransfer.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"

namespace derivean::world {
namespace {

// A contact can straddle two stock owners. Its area-integrated change
// is the flux through their common edge. Charge both sides once, then
// subtract this redistribution before fitting the underlying surface.
std::vector<double> bedHeights(const Terrain& terrain, const WorldGrid& grid, std::span<const double> heights) {
    std::vector<std::uint32_t> uses(terrain.rifts.size());
    for (auto index : terrain.indices) {
        ++uses[index];
    }
    const double radius = grid.planetRadiusMeters;
    std::vector<double> volumes(grid.totalCellCount);
    constexpr std::array sides{2U, 1U, 3U, 0U};
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto& corners = grid.cellPolygonCornerDirections[cell];
        for (auto index : terrainRiftIndices(terrain, cell)) {
            if (uses[index] < 2) {
                continue;
            }
            const auto neighbors = surfaceNeighbors(grid, cell);
            for (unsigned edge = 0; edge < 4; ++edge) {
                const auto neighbor = neighbors[sides[edge]];
                if (neighbor <= cell || !std::ranges::contains(terrainRiftIndices(terrain, neighbor), index)) {
                    continue;
                }
                const double change =
                    riftEdgeVolumeCubicMeters(terrain.rifts[index], radius, corners[edge], corners[(edge + 1) % 4]);
                volumes[cell] += change;
                volumes[neighbor] -= change;
            }
        }
    }
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const double height = heights.empty() ? 0. : heights[cell];
        const double correction = volumes[cell] / grid.cellAreasSquareMeters[cell];
        volumes[cell] =
            correction == 0. ? height : radialHeightMeters(radius, equivalentHeightMeters(radius, height) - correction);
    }
    return volumes;
}

bool boundTerrain(Terrain& terrain) {
    double fall = 0., rise = 0.;
    for (const auto& rift : terrain.rifts) {
        fall = std::max(fall, std::abs(rift.halfStepMeters) + rift.overlapMeters);
        rise = std::max(rise, std::abs(rift.halfStepMeters) + riftOpeningSquareMeters(rift) / rift.flankWidthMeters);
    }
    const double radius = terrain.radiusMeters;
    const double minimum = equivalentHeightMeters(radius, terrain.base.minimumHeightMeters) - fall;
    const double maximum = equivalentHeightMeters(radius, terrain.base.maximumHeightMeters) + rise;
    if (!(minimum > -radius / 3.) || !std::isfinite(maximum)) {
        return false;
    }
    terrain.minimumHeightMeters = radialHeightMeters(radius, minimum);
    terrain.maximumHeightMeters = radialHeightMeters(radius, maximum);
    return std::isfinite(terrain.minimumHeightMeters) && std::isfinite(terrain.maximumHeightMeters);
}

} // namespace

std::shared_ptr<const Terrain> buildTerrain(const WorldGrid& grid, std::span<const double> surfaceDisplacementsMeters,
                                            std::vector<TerrainRift> rifts) {
    if (!grid.terrainStencil ||
        (!surfaceDisplacementsMeters.empty() && surfaceDisplacementsMeters.size() != grid.totalCellCount) ||
        grid.cellAreasSquareMeters.size() != grid.totalCellCount) {
        return {};
    }
    auto terrain = std::make_shared<Terrain>();
    terrain->radiusMeters = grid.planetRadiusMeters;
    terrain->rifts = std::move(rifts);
    if (!indexRifts(*terrain, grid)) {
        return {};
    }
    std::vector<double> adjusted;
    if (terrain->indices.size() > terrain->rifts.size()) {
        adjusted = bedHeights(*terrain, grid, surfaceDisplacementsMeters);
        surfaceDisplacementsMeters = adjusted;
    }
    auto base = buildTerrainBase(grid, *grid.terrainStencil, surfaceDisplacementsMeters);
    if (!base) {
        return {};
    }
    terrain->base = std::move(*base);
    if (!boundTerrain(*terrain)) {
        return {};
    }
    return terrain;
}

} // namespace derivean::world
