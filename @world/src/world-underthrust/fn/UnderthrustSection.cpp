#include "world-underthrust/fn/UnderthrustSection.hpp"

#include "world-body/fn/Surface.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/fn/TerrainLimits.hpp"
#include "world-underthrust/fn/UnderthrustFloor.hpp"
#include "world-underthrust/fn/UnderthrustKey.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <cmath>
#include <exception>

namespace derivean::world {
namespace {

bool positive(double value) noexcept {
    return value > 0. && std::isfinite(value);
}

// The bend is prescribed in volume per reference area. Adding the same
// thickness everywhere keeps the integrated volume independent of the bend.
double coverMeters(const UnderthrustSection& section, double distanceMeters) noexcept {
    return section.entryCoverMeters + .5 * distanceMeters * distanceMeters / section.radiusMeters;
}

bool validDimensions(const UnderthrustSection& section) noexcept {
    return positive(section.edgeLengthMeters) && positive(section.reachMeters) && positive(section.radiusMeters) &&
           section.radiusMeters < section.referenceRadiusMeters && std::isfinite(section.referenceRadiusMeters) &&
           section.entryCoverMeters >= 0. && std::isfinite(section.entryCoverMeters) &&
           positive(section.equivalentThicknessMeters) && positive(section.surfaceRadiusMeters);
}

// Invert (surface³ - radius³) / (3 reference²). Factor the difference of cubes
// to recover small depths without multiplying a rounded near-unit ratio by a planetary radius.
double boundaryRadiusMeters(const UnderthrustSection& section, double volumePerAreaMeters) noexcept {
    const double surface = section.surfaceRadiusMeters;
    const double ratio = section.referenceRadiusMeters / surface;
    const double tripleDepth = 3. * volumePerAreaMeters * ratio * ratio;
    const double radiusRatio = std::cbrt(1. - tripleDepth / surface);
    return surface - tripleDepth / (1. + radiusRatio * (1. + radiusRatio));
}

// The projection assumes a homogeneous stock filling the entire root, including
// after a horizontal or depth split. Check the stored range before indexing it.
std::optional<MaterialView> upperStock(const MaterialInventory& inventory, const VolumeAddress& root) {
    if (inventory.layouts.contains(root) || inventory.partIndex.contains(root)) {
        return {};
    }
    const auto block = readBlock(inventory, root.block, root.root[2]);
    const auto index = root.root[1] * inventory.grid->panelWidth + root.root[0];
    if (!block || index >= block->ranges.size()) {
        return {};
    }
    const auto& range = block->ranges[index];
    if (range.state != MaterialState::Single || range.count != 1 || range.first >= block->portions.size() ||
        !validPortion(inventory, block->portions[range.first])) {
        return {};
    }
    return MaterialView{.owner = root,
                        .state = range.state,
                        .portions = std::span{block->portions}.subspan(range.first, 1),
                        .block = block.get(),
                        .pinned = block,
                        .first = range.first,
                        .inventory = &inventory};
}

// Prove that the marked thickness fits even on the lowest ray. The host
// patch is bilinear plus a bounded [0,1] correction. Rifts are disjoint,
// and their floor bounds the solid column from below even under a roof.
bool fitsTerrain(const Terrain& terrain, const WorldGrid& grid, std::uint32_t host,
                 const UnderthrustSection& section) noexcept {
    if (terrain.radiusMeters != grid.planetRadiusMeters || terrain.base.panelWidth != grid.panelWidth ||
        terrain.offsets.size() != grid.totalCellCount + 1 ||
        (!terrain.base.patches.empty() && terrain.base.patches.size() != grid.totalCellCount)) {
        return false;
    }
    const double reference = section.referenceRadiusMeters;
    const double base = equivalentHeightMeters(reference, section.baseRadiusMeters - reference);
    return section.equivalentThicknessMeters <= terrainColumnLimits(terrain, host).min - base;
}

std::optional<UnderthrustSection> resolveSection(const MaterialInventory& inventory, const Underthrust& part,
                                                 QuantityCount claimedMassCounts) noexcept try {
    if (!inventory.grid || part.hostSide >= 4 || part.massCounts <= 0 || !positive(part.footprintSquareMeters) ||
        !(part.normalForceNewtons >= 0.) || !std::isfinite(part.normalForceNewtons)) {
        return {};
    }
    const auto& grid = *inventory.grid;
    const auto host = part.hostCellIndex;
    const auto source = part.sourceCellIndex;
    const auto sector = interfaceSector(grid, host, part.hostSide);
    if (!sector || !(part.footprintSquareMeters <= sector->areaSquareMeters) ||
        !validColumnDisplacements(inventory, host) || !validColumnDisplacements(inventory, source) ||
        surfaceNeighbors(grid, host)[part.hostSide] != source) {
        return {};
    }
    const auto& radii = grid.sphericalRadiiMeters;
    const double reference = grid.planetRadiusMeters;
    const auto surfaceFace = std::ranges::find(radii, reference);
    if (surfaceFace == radii.end() || surfaceFace == radii.begin()) {
        return {};
    }
    const auto layer = static_cast<std::uint32_t>(surfaceFace - radii.begin() - 1);
    const auto plane = grid.transitionIntervals + layer;
    const auto root = columnAddress(grid, plane, host);
    const auto stock = upperStock(inventory, root);
    const auto neighbor = upperStock(inventory, columnAddress(grid, plane, source));
    if (!stock || !neighbor || stock->portions.front().composition != neighbor->portions.front().composition ||
        definitionAt(*stock, 0).identity != definitionAt(*neighbor, 0).identity) {
        return {};
    }
    const auto available = stock->portions.front().balance.mass;
    if (claimedMassCounts > available) {
        return {};
    }

    const double surface = reference + surfaceDisplacementMeters(inventory, host);
    const double entrance = std::min(surface, reference + surfaceDisplacementMeters(inventory, source));
    const double base = radii[layer] + radialDisplacementMeters(inventory, root, false);
    const auto volumePerArea = [&](double innerRadiusMeters) {
        return sectorVolumeCubicMeters(1., innerRadiusMeters, surface) / (reference * reference);
    };
    const double capacity = volumePerArea(base);
    const double fraction = static_cast<double>(part.massCounts) / static_cast<double>(available);
    const UnderthrustSection section{.edgeLengthMeters = sector->edgeLengthMeters,
                                     .reachMeters = part.footprintSquareMeters / sector->edgeLengthMeters,
                                     .radiusMeters = reference - radii[layer],
                                     .entryCoverMeters = volumePerArea(entrance),
                                     .equivalentThicknessMeters =
                                         capacity * fraction *
                                         (grid.cellAreasSquareMeters[host] / part.footprintSquareMeters),
                                     .surfaceRadiusMeters = surface,
                                     .referenceRadiusMeters = reference,
                                     .baseRadiusMeters = base};
    // The deepest point is at full reach. Check before rounding back to absolute radii.
    if (!validDimensions(section) || !positive(capacity) ||
        section.equivalentThicknessMeters > capacity - coverMeters(section, section.reachMeters) ||
        (inventory.terrain && !fitsTerrain(*inventory.terrain, grid, host, section))) {
        return {};
    }
    return section;
} catch (const std::exception&) {
    // An unreadable backing plane or invalid catalog reference supplies no stock.
    return {};
}

} // namespace

std::optional<UnderthrustSection> underthrustSection(const MaterialInventory& inventory,
                                                     const Underthrust& part) noexcept {
    return resolveSection(inventory, part, part.massCounts);
}

std::optional<UnderthrustSpan> underthrustSpan(const UnderthrustSection& section, double distanceMeters) noexcept {
    if (!validDimensions(section) || !(distanceMeters >= 0. && distanceMeters <= section.reachMeters)) {
        return {};
    }
    const double cover = coverMeters(section, distanceMeters);
    const double top = boundaryRadiusMeters(section, cover);
    const double bottom = boundaryRadiusMeters(section, cover + section.equivalentThicknessMeters);
    if (!(bottom > 0. && bottom <= top && top <= section.surfaceRadiusMeters)) {
        return {};
    }
    return UnderthrustSpan{top, bottom};
}

std::optional<UnderthrustColumn> underthrustColumn(const UnderthrustSection& section, double distanceMeters,
                                                   const TerrainColumn& terrain) noexcept {
    if (!validDimensions(section) || !(distanceMeters >= 0. && distanceMeters <= section.reachMeters) ||
        !positive(section.baseRadiusMeters)) {
        return {};
    }
    // Hemingway & Matsuyama (2017), equation 9 (docs/credits.md). In
    // volume per reference area a gap can be removed and reinserted by
    // translation alone. The local cover yields first at the moving base.
    const double reference = section.referenceRadiusMeters;
    const auto height = [reference](double radial) {
        return equivalentHeightMeters(reference, radial);
    };
    const auto radius = [&](double equivalent) {
        // Inversion and addition at planetary radius can round an exact
        // contact one binary64 spacing below the known basal radius.
        return std::max(section.baseRadiusMeters, reference + radialHeightMeters(reference, equivalent));
    };
    // A filled undercut still interrupts the older rock. Remove that
    // fill with the void before measuring the surface deposit and bend.
    if (!(terrain.surfaceLavaThicknessMeters >= 0. && terrain.undercutLavaThicknessMeters >= 0.)) {
        return {};
    }
    const double surface = height(terrain.surfaceHeightMeters) - terrain.surfaceLavaThicknessMeters;
    const double base = height(section.baseRadiusMeters - reference);
    const bool filled = terrain.undercutLavaThicknessMeters > 0.;
    const bool separated = hasTerrainGap(terrain) || filled;
    const double floor = separated ? underthrustFloorMeters(terrain, reference) : 0.;
    if (separated && !(terrain.floorHeightMeters <= terrain.ceilingHeightMeters &&
                       terrain.ceilingHeightMeters <= terrain.surfaceHeightMeters &&
                       terrain.floorHeightMeters >= section.baseRadiusMeters - reference && floor >= base)) {
        return {};
    }
    const double ceiling = separated ? height(terrain.ceilingHeightMeters) : 0.;
    const double gap = ceiling - floor;
    const double thickness = section.equivalentThicknessMeters;
    const double capacity = surface - gap - base;
    if (!(capacity >= thickness) || !std::isfinite(capacity)) {
        return {};
    }
    const double cover = std::min(coverMeters(section, distanceMeters), capacity - thickness);
    const double top = surface - cover;
    const double bottom = top - thickness;
    if (!separated || bottom >= ceiling) {
        return UnderthrustColumn{{radius(top), radius(bottom)}};
    }
    if (top <= ceiling) {
        return UnderthrustColumn{{radius(top - gap), radius(bottom - gap)}};
    }
    const double floorRadius = filled ? radius(floor) : reference + terrain.floorHeightMeters;
    return UnderthrustColumn{{radius(top), reference + terrain.ceilingHeightMeters},
                             UnderthrustSpan{floorRadius, radius(bottom - gap)}};
}

bool validUnderthrusts(const MaterialInventory& inventory) noexcept {
    const Underthrust* previous = nullptr;
    QuantityCount claimed{};
    for (const auto& part : inventory.underthrusts) {
        if (previous && underthrustKey(*previous) >= underthrustKey(part)) {
            return false;
        }
        if (!previous || previous->hostCellIndex != part.hostCellIndex) {
            claimed = 0;
        }
        if (__builtin_add_overflow(claimed, part.massCounts, &claimed) || !resolveSection(inventory, part, claimed)) {
            return false;
        }
        previous = &part;
    }
    return true;
}

} // namespace derivean::world
