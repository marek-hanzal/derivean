#include "world-layout/fn/Layout.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-strata/fn/Strata.hpp"
#include "world-volume/fn/Partition.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

namespace derivean::world {
namespace {
double containedVolume(const WorldGrid& grid, const VolumeAddress& root, const MaterialLayout& layout,
                       const MaterialPatch& patch) {
    const auto cube = enclosingCube(layout, patch);
    const auto center = framePosition(layout, cube.centerMeters);
    const auto result = intersectCube(grid, {}, cube);
    if (!result || std::ranges::find(result->parts, root, &VoxelPart::address) == result->parts.end()) {
        return 0.;
    }
    auto window = intersection::cellWindow(grid, cube, root);
    for (unsigned axis = 0; axis < 3; ++axis) {
        intersection::restrictWindow(
            window, {scaleVector(layout.axes[axis], -1.), center[axis] - patch.boundsMeters.lower[axis]});
        intersection::restrictWindow(window, {layout.axes[axis], patch.boundsMeters.upper[axis] - center[axis]});
    }
    return intersection::windowVolume(window, cube);
}

} // namespace

bool assignLayout(MaterialInventory& inventory, VolumeAddress root, MaterialLayout layout) {
    const auto view = materialAt(inventory, root);
    if (view.state == MaterialState::Unavailable || root != view.owner || !layout.inserts.empty() ||
        layout.patches.empty() || !validFill(layout.background, view.portions.size(), view.state) ||
        inventory.layouts.contains(root) || inventory.partIndex.contains(root) ||
        std::ranges::any_of(view.portions, isAdvected) || !preparePatches(layout, view.portions.size(), view.state)) {
        return false;
    }
    double total = 0., correction = 0.;
    for (auto& patch : layout.patches) {
        if (patch.cut || !patch.other.ordinals.empty() || patch.other.poreHost) {
            return false;
        }
        const double volume = containedVolume(*inventory.grid, root, layout, patch);
        if (!(volume > 0.)) {
            return false;
        }
        patch.occupiedCubicMeters = volume;
        for (auto ordinal : patch.fill.ordinals) {
            layout.supportCubicMeters[ordinal] += volume;
        }
        const double corrected = volume - correction;
        const double sum = total + corrected;
        correction = (sum - total) - corrected;
        total = sum;
    }
    const double available = volumeCubicMeters(*inventory.grid, root);
    if (total > available * (1. + 1.e-9)) {
        return false;
    }
    for (auto ordinal : layout.background.ordinals) {
        layout.supportCubicMeters[ordinal] += std::max(0., available - total);
    }
    for (double volume : layout.supportCubicMeters) {
        if (!(volume > 0.)) {
            return false;
        }
    }
    inventory.layouts.emplace(root, std::move(layout));
    return true;
}

MaterialRegion regionOf(const MaterialView& view, const MaterialFill* fill, std::optional<PartIdentity> body) {
    MaterialRegion region;
    if (fill) {
        const MaterialOwner owner = body ? MaterialOwner{*body} : MaterialOwner{view.owner};
        region.state = fill->ordinals.empty()       ? MaterialState::Empty
                       : fill->ordinals.size() == 1 ? MaterialState::Single
                                                    : MaterialState::Mixture;
        for (auto ordinal : fill->ordinals) {
            region.owners.push_back({owner, ordinal});
        }
        if (fill->poreHost) {
            region.poreHost = PortionAddress{owner, *fill->poreHost};
        }
    } else {
        region.state = view.state;
        if (view.state == MaterialState::Separate) {
            region.unlocatedStock = view.owner;
        }
        if (view.state == MaterialState::Single || view.state == MaterialState::Mixture) {
            for (std::size_t index = 0; index < view.portions.size(); ++index) {
                region.owners.push_back({view.owner, index});
            }
        }
    }
    return region;
}

std::optional<Vector3Double> localPointInCube(const MetricCube& cube, Vector3Double positionMeters) {
    const auto offset = localPosition({cube.centerMeters, cube.axes}, positionMeters);
    for (int axis = 1; axis <= 3; ++axis) {
        const double value = projectAxis(offset, axis) * (dominantPanel(cube.axes[axis - 1]) % 2 ? -1. : 1.);
        if (!(value >= -.5 * cube.edgeMeters && value < .5 * cube.edgeMeters)) {
            return {};
        }
    }
    return offset;
}

MaterialRegion stratumRegion(const MaterialView& view, std::size_t ordinal) {
    return {MaterialState::Single, {{view.owner, ordinal}}, {}, {}};
}

MaterialRegion materialAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters) {
    if (!inventory.grid) {
        return {};
    }
    const double measuredRadius = computeVectorLength(positionMeters);
    const double outerRadius = inventory.grid->outerRadiusMeters;
    if (!std::isfinite(measuredRadius) || measuredRadius - outerRadius > projectionRoundoff * outerRadius) {
        return {};
    }
    // A direction rescaled to the closed outer cut can round just outside it.
    // Use the same distance allowance as the other radial cuts in sampleVolume.
    const double radius = std::min(measuredRadius, outerRadius);
    auto sample = sampleVolume(*inventory.grid, {}, radius == 0. ? Vector3Double{1., 0., 0.} : positionMeters,
                               inventory.grid->planetRadiusMeters - radius);
    if (!sample) {
        return {};
    }
    const auto& root = sample->address;
    if (surfaceSide(*inventory.grid, root) &&
        !validColumnDisplacements(inventory,
                                  surfaceIndex(inventory.grid->panelWidth, root.block, root.root[0], root.root[1]))) {
        return {};
    }
    const auto owner =
        inventory.terrain ? displacedOwner(inventory, root, positionMeters) : displacedOwner(inventory, root, radius);
    return materialWithinView(materialAt(inventory, owner), positionMeters);
}

MaterialRegion materialWithinView(const MaterialView& view, Vector3Double positionMeters) {
    if (!view.inventory) {
        return {};
    }
    const auto& inventory = *view.inventory;
    if (const auto entries = inventory.partIndex.find(view.owner); entries != inventory.partIndex.end()) {
        for (const auto& entry : entries->second) {
            const auto& layout = inventory.movingParts.at(entry.part).layout;
            const auto& patch = layout.patches.at(entry.patch);
            if (containsPoint(layout, patch, positionMeters)) {
                const auto offset = subtractVectors(localPosition({layout.originMeters, layout.axes}, positionMeters),
                                                    patch.centerInFrameMeters);
                return regionOf(view, patch.cut && !acceptsPoint(*patch.cut, offset) ? &patch.other : &patch.fill,
                                entry.part);
            }
        }
    }
    const auto found = inventory.layouts.find(view.owner);
    if (found != inventory.layouts.end()) {
        for (const auto& insert : found->second.inserts) {
            if (const auto offset = localPointInCube(insert.cube, positionMeters)) {
                return regionOf(view, insert.cut && !acceptsPoint(*insert.cut, *offset) ? &insert.other : &insert.fill);
            }
        }
        for (const auto& patch : found->second.patches) {
            if (containsPoint(found->second, patch, positionMeters)) {
                return regionOf(view, &patch.fill);
            }
        }
    }
    if (std::ranges::any_of(view.portions, isAdvected)) {
        const auto ordinal = stratumAtPoint(view, positionMeters);
        return ordinal ? stratumRegion(view, *ordinal) : MaterialRegion{};
    }
    return regionOf(view, found == inventory.layouts.end() ? nullptr : &found->second.background);
}

std::optional<double> specificInternalEnergyAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters) {
    return specificInternalEnergyInRegion(inventory, materialAtPoint(inventory, positionMeters));
}

std::optional<double> specificInternalEnergyInRegion(const MaterialInventory& inventory, const MaterialRegion& region) {
    double massDensity = 0., internalEnergyDensity = 0.;
    for (const auto& owner : region.owners) {
        const double support = portionSupportCubicMeters(inventory, owner);
        if (!(support > 0.)) {
            return {};
        }
        // Only densities participate at a point. One owner can also fill disjoint patches.
        const auto& balance = portionAt(inventory, owner).balance;
        if (region.owners.size() == 1) {
            return specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass);
        }
        massDensity += massKilograms(balance) / support;
        internalEnergyDensity += internalEnergyJoules(balance) / support;
    }
    if (!(massDensity > 0.) || !std::isfinite(internalEnergyDensity / massDensity)) {
        return {};
    }
    return internalEnergyDensity / massDensity;
}
} // namespace derivean::world
