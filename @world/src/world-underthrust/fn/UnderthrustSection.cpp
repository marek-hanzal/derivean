#include "world-underthrust/fn/UnderthrustSection.hpp"

#include "world-body/fn/Surface.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <utility>

namespace derivean::world {
namespace {

auto hostKey(const Underthrust& part) noexcept {
    return std::pair{part.hostCellIndex, part.hostSide};
}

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
                                     .referenceRadiusMeters = reference};
    // The deepest point is at full reach. Check before rounding back to absolute radii.
    if (!validDimensions(section) || !positive(capacity) ||
        section.equivalentThicknessMeters > capacity - coverMeters(section, section.reachMeters)) {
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

const Underthrust* underthrustAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters) noexcept {
    if (!inventory.grid || inventory.underthrusts.empty()) {
        return nullptr;
    }
    const auto& grid = *inventory.grid;
    const auto host = locateSurfaceCell(grid, positionMeters);
    const double radius = computeVectorLength(positionMeters);
    if (host >= grid.totalCellCount || !positive(radius)) {
        return nullptr;
    }
    const auto position = interfacePosition(grid, host, positionMeters);
    if (!position) {
        return nullptr;
    }
    const auto key = std::pair{host, position->side};
    const auto found = std::ranges::lower_bound(inventory.underthrusts, key, {}, hostKey);
    if (found == inventory.underthrusts.end() || hostKey(*found) != key) {
        return nullptr;
    }
    const auto section = underthrustSection(inventory, *found);
    if (!section) {
        return nullptr;
    }
    // A unit ray scaled by a planetary radius can round across the tip or either
    // cap. Resolve ties only when the two uncertainty bands are disjoint.
    const double uncertainty = projectionRoundoff * grid.outerRadiusMeters;
    double distance = position->coveredAreaSquareMeters / section->edgeLengthMeters;
    if (section->reachMeters > 2. * uncertainty && std::abs(distance - section->reachMeters) <= uncertainty) {
        distance = section->reachMeters;
    }
    const auto span = underthrustSpan(*section, distance);
    if (!span) {
        return nullptr;
    }
    if (span->topRadiusMeters - span->bottomRadiusMeters > 2. * uncertainty) {
        if (std::abs(radius - span->topRadiusMeters) <= uncertainty) {
            return nullptr;
        }
        if (std::abs(radius - span->bottomRadiusMeters) <= uncertainty) {
            return &*found;
        }
    }
    return radius >= span->bottomRadiusMeters && radius < span->topRadiusMeters ? &*found : nullptr;
}

bool validUnderthrusts(const MaterialInventory& inventory) noexcept {
    const Underthrust* previous = nullptr;
    QuantityCount claimed{};
    for (const auto& part : inventory.underthrusts) {
        if (previous && hostKey(*previous) >= hostKey(part)) {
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
