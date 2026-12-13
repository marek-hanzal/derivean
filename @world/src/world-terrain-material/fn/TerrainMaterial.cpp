#include "world-terrain-material/fn/TerrainMaterial.hpp"

#include "world-body/fn/Surface.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-terrain-sample/fn/TerrainPieces.hpp"
#include "world-terrain/schema/Terrain.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>

namespace derivean::world {
namespace {

// In probe coordinates the nearest and furthest points from the planetary
// centre minimize and maximize each squared component independently.
std::array<double, 2> radialExtent(const MetricCube& cube) {
    double minimumSquared = 0., maximumSquared = 0.;
    const double halfEdge = .5 * cube.edgeMeters;
    for (const auto& axis : cube.axes) {
        const double center = std::abs(computeDotProduct(cube.centerMeters, axis));
        const double nearest = std::max(0., center - halfEdge);
        const double furthest = center + halfEdge;
        minimumSquared += nearest * nearest;
        maximumSquared += furthest * furthest;
    }
    return {std::sqrt(minimumSquared), std::sqrt(maximumSquared)};
}

bool measureColumn(const MaterialInventory& inventory, const MetricCube& cube, std::uint32_t cell,
                   const VolumeAddress& rock, const VolumeAddress& exterior, double expected,
                   std::vector<TerrainFragment>& fragments) {
    // A cut can leave either stock with zero volume. Validate both before
    // clipping so a void cannot conceal an insert, a moving part or a stratum.
    const auto indexed = [&](const VolumeAddress& owner) {
        return inventory.layouts.contains(owner) || inventory.partIndex.contains(owner);
    };
    if (indexed(rock) || indexed(exterior)) {
        return false;
    }
    const auto exteriorStock = materialAt(inventory, exterior);
    const auto rockStock = materialAt(inventory, rock);
    if (exteriorStock.owner != exterior || rockStock.owner != rock || !exteriorStock.portions.empty() ||
        std::ranges::any_of(rockStock.portions, isAdvected)) {
        return false;
    }
    std::vector<TerrainPiece> pieces;
    if (!appendTerrainPieces(*inventory.terrain, *inventory.grid, cube, cell, pieces)) {
        return false;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    const auto start = fragments.size();
    double total = 0.;
    for (auto& piece : pieces) {
        if (piece.owner != rock && piece.owner != exterior) {
            return false;
        }
        const double amount = intersection::windowVolume(piece.window, cube);
        if (!std::isfinite(amount) || amount < -roundoff) {
            return false;
        }
        if (amount > 0.) {
            const auto& stock = piece.owner == rock ? rockStock : exteriorStock;
            fragments.push_back({std::move(piece), amount, stock});
            total += amount;
        }
    }
    return fragments.size() > start && std::abs(total - expected) <= volume * 1.e-9;
}

} // namespace

bool measureTerrain(const MaterialInventory& inventory, const MetricCube& cube, const VoxelIntersection& reference,
                    std::vector<TerrainFragment>& fragments) {
    const auto& terrain = *inventory.terrain;
    const auto& grid = *inventory.grid;
    // The undisturbed reference sphere already has exact curved contacts,
    // including the topology of a grazing probe.
    if (terrain.rifts.empty() && terrain.lava.lobes.empty() && terrain.minimumHeightMeters == 0. &&
        terrain.maximumHeightMeters == 0.) {
        return true;
    }
    const auto [minimum, maximum] = radialExtent(cube);
    const double padding = projectionRoundoff * grid.outerRadiusMeters;
    if (maximum + padding < grid.planetRadiusMeters + terrain.minimumHeightMeters ||
        minimum - padding > grid.planetRadiusMeters + terrain.maximumHeightMeters) {
        return true;
    }

    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    if (surface == radii.begin() || surface == radii.end() || std::next(surface) == radii.end() ||
        reference.outsideCubicMeters > 0. || terrain.radiusMeters != grid.planetRadiusMeters) {
        return false;
    }
    const auto exteriorLayer = grid.transitionIntervals + static_cast<std::uint32_t>(surface - radii.begin());
    // A displaced base can put part or all of an originally deeper interval
    // in the upper stock. Group by angle before testing the actual radial walls.
    std::map<std::uint32_t, double> columns;
    bool touchesOtherStock = false;
    for (const auto& part : reference.parts) {
        const auto& root = part.address;
        if (root.block == centerBlock || root.root[2] < grid.transitionIntervals) {
            touchesOtherStock = true;
            continue;
        }
        columns[surfaceIndex(grid.panelWidth, root.block, root.root[0], root.root[1])] += part.volumeCubicMeters;
    }

    for (const auto& [cell, expected] : columns) {
        if (!validColumnDisplacements(inventory, cell)) {
            return false;
        }
        const auto rock = columnAddress(grid, exteriorLayer - 1, cell);
        const auto exterior = columnAddress(grid, exteriorLayer, cell);
        const double lower = *std::prev(surface) + radialDisplacementMeters(inventory, rock, false);
        const double upper = *std::next(surface) + radialDisplacementMeters(inventory, exterior, true);
        if (minimum < lower || maximum > upper) {
            touchesOtherStock = true;
        }
        if (maximum <= lower || minimum >= upper) {
            continue;
        }
        if (!measureColumn(inventory, cube, cell, rock, exterior, expected, fragments)) {
            return false;
        }
    }

    if (touchesOtherStock) {
        // A distant rift can widen the global height range past another
        // column's base. Keep its curved contacts when the terrain and mean
        // surface put the entire probe on the same side in each touched column.
        for (const auto& fragment : fragments) {
            const auto& owner = fragment.geometry.owner;
            const double mean = grid.planetRadiusMeters + surfaceDisplacementMeters(inventory, owner);
            if (owner.root[2] == exteriorLayer ? minimum < mean : maximum > mean) {
                return false;
            }
        }
        fragments.clear();
        return true;
    }

    double total = 0.;
    for (const auto& fragment : fragments) {
        total += fragment.volumeCubicMeters;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    return std::abs(total - volume) <= volume * 1.e-9;
}

} // namespace derivean::world
