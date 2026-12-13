#include "world-terrain/fn/BuildTerrain.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain-balance/fn/RiftTransfer.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainLimits.hpp"

namespace derivean::world {
namespace {

// A contact can straddle two stock owners. Its area-integrated change
// is the flux through their common edge. Charge both sides once, then
// subtract this redistribution before fitting the underlying surface.
void bedHeights(const Terrain& terrain, const WorldGrid& grid, std::span<const double> heights,
                std::span<double> volumes) {
    std::vector<std::uint32_t> uses(terrain.rifts.size());
    for (auto index : terrain.indices) {
        ++uses[index];
    }
    const double radius = grid.planetRadiusMeters;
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
}

bool boundTerrain(Terrain& terrain) {
    double fall = 0., rise = 0.;
    for (const auto& rift : terrain.rifts) {
        const auto limits = terrainRiftLimits(rift);
        fall = std::max(fall, -limits.min);
        rise = std::max(rise, limits.max);
    }
    if (!terrain.lava.maximumThicknessMeters.empty()) {
        rise += std::ranges::max(terrain.lava.maximumThicknessMeters);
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
    Terrain terrain{};
    terrain.radiusMeters = grid.planetRadiusMeters;
    terrain.rifts = std::move(rifts);
    if (!indexRifts(terrain, grid) || !fitTerrainBed(terrain, grid, surfaceDisplacementsMeters)) {
        return {};
    }
    return std::make_shared<const Terrain>(std::move(terrain));
}

bool fitTerrainBed(Terrain& terrain, const WorldGrid& grid, std::span<const double> surfaceDisplacementsMeters) {
    if (!grid.terrainStencil || terrain.radiusMeters != grid.planetRadiusMeters ||
        (!surfaceDisplacementsMeters.empty() && surfaceDisplacementsMeters.size() != grid.totalCellCount) ||
        grid.cellAreasSquareMeters.size() != grid.totalCellCount || terrain.offsets.size() != grid.totalCellCount + 1) {
        return false;
    }

    std::vector<double> adjusted;
    const auto hasChannel = [](const TerrainRift& rift) {
        return rift.lava.fillMeters != 0. || rift.lava.roofMeters != 0.;
    };
    if (terrain.indices.size() > terrain.rifts.size() || !terrain.lava.lobes.empty() ||
        std::ranges::any_of(terrain.rifts, hasChannel)) {
        adjusted.resize(grid.totalCellCount);
        if (!indexLava(terrain.lava, grid, adjusted) || !addLavaChannelVolumes(terrain, grid, adjusted)) {
            return false;
        }
        // Every local increment already belongs to one of the coarse stocks.
        bedHeights(terrain, grid, surfaceDisplacementsMeters, adjusted);
        surfaceDisplacementsMeters = adjusted;
    }
    auto base = buildTerrainBase(grid, *grid.terrainStencil, surfaceDisplacementsMeters);
    if (!base) {
        return false;
    }
    terrain.base = std::move(*base);
    return boundTerrain(terrain);
}

} // namespace derivean::world
