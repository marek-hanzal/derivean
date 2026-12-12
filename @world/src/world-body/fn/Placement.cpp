#include "world-body/fn/Placement.hpp"
#include "world-body/fn/PatchMoments.hpp"
#include "world-layout/fn/OccupiedSpace.hpp"
#include "world-voxel/fn/IntersectCube.hpp"
#include <algorithm>

namespace derivean::world {
namespace {

bool preparePart(const MaterialInventory& inventory, MovingPart& part) {
    for (const auto& contribution : part.portions) {
        if (!validPortion(inventory, contribution.portion) ||
            std::ranges::find(inventory.definitions, contribution.identity, &MaterialDefinition::identity) ==
                inventory.definitions.end()) {
            return false;
        }
    }
    auto& layout = part.layout;
    if (!layout.inserts.empty() || !layout.background.ordinals.empty() || layout.background.poreHost ||
        !preparePatches(layout, part.portions.size(), MaterialState::Separate)) {
        return false;
    }
    for (auto& patch : layout.patches) {
        if (patch.fill.ordinals.empty() || (!patch.cut && (!patch.other.ordinals.empty() || patch.other.poreHost))) {
            return false;
        }
        patch.occupiedCubicMeters = 1.;
        for (unsigned axis = 0; axis < 3; ++axis) {
            patch.occupiedCubicMeters *= patch.boundsMeters.upper[axis] - patch.boundsMeters.lower[axis];
        }
        if (!std::isnormal(patch.occupiedCubicMeters)) {
            return false;
        }
        if (patch.cut &&
            (patch.other.ordinals.empty() || !validFill(patch.other, part.portions.size(), MaterialState::Separate))) {
            return false;
        }
        if (!visitPatchMoments(patch, [&](const MaterialFill& fill, Vector3Double, const CutMoments& moments) {
                for (auto ordinal : fill.ordinals) {
                    layout.supportCubicMeters[ordinal] += moments.volumeCubicMeters;
                }
            })) {
            return false;
        }
    }
    return std::ranges::all_of(layout.supportCubicMeters, [](double volume) {
        return volume > 0. && std::isfinite(volume);
    });
}

bool available(const MaterialInventory& inventory, PartIdentity identity, VolumeAddress root, const MetricCube& cube,
               const PatchPlanes& walls) {
    using namespace intersection;
    auto window = cellWindow(*inventory.grid, cube, root);
    if (root.block != centerBlock && !window.lower) {
        return true;
    }
    for (const auto& wall : walls) {
        restrictWindow(window, wall);
    }
    const auto view = materialAt(inventory, root);
    const auto clear = [&](const ContactWindow& overlap) {
        const auto volume = windowVolume(overlap, cube);
        return volume == 0.;
    };
    if (view.state != MaterialState::Empty) {
        auto pieces = piecesIn(inventory, root, cube);
        if (!includeInserts(pieces, inventory, view, cube)) {
            return false;
        }
        for (const auto& piece : pieces) {
            if (regionOf(view, piece.replacement ? piece.replacement : piece.fill).state == MaterialState::Empty) {
                continue;
            }
            auto overlap = window;
            clipPiece(overlap, inventory, cube, piece);
            if (!clear(overlap)) {
                return false;
            }
        }
    }
    const auto occupants = inventory.partIndex.find(root);
    if (occupants == inventory.partIndex.end()) {
        return true;
    }
    for (const auto& entry : occupants->second) {
        if (entry.part == identity) {
            continue;
        }
        const auto& layout = inventory.movingParts.at(entry.part).layout;
        auto overlap = window;
        for (const auto& wall : patchPlanes(layout, layout.patches.at(entry.patch), cube.centerMeters)) {
            restrictWindow(overlap, wall);
        }
        if (!clear(overlap)) {
            return false;
        }
    }
    return true;
}

// The maximum radius of a convex patch is attained at a corner.
bool insidePlanet(const WorldGrid& grid, const MaterialLayout& layout, const MaterialPatch& patch) {
    const auto& bounds = patch.boundsMeters;
    const MaterialFrame frame{layout.originMeters, layout.axes};
    for (unsigned corner = 0; corner < 8; ++corner) {
        const auto coordinate = [&](unsigned axis) {
            return corner & (1u << axis) ? bounds.upper[axis] : bounds.lower[axis];
        };
        const auto position = planetPosition(frame, {coordinate(0), coordinate(1), coordinate(2)});
        if (!(computeVectorLength(position) <= grid.outerRadiusMeters)) {
            return false;
        }
    }
    return true;
}

bool publish(MaterialInventory& inventory, PartIdentity identity, MovingPart part) {
    const auto rotation = unitRotation(part.orientation);
    if (!rotation) {
        return false;
    }
    part.orientation = *rotation;
    auto& layout = part.layout;
    layout.axes = bodyFrame(layout.originMeters, *rotation).axes;
    if (!partMotion(part)) {
        return false;
    }
    decltype(inventory.partIndex) touched;
    for (std::size_t index = 0; index < layout.patches.size(); ++index) {
        const auto& patch = layout.patches[index];
        const auto cube = enclosingCube(layout, patch);
        const auto roots = candidateRoots(*inventory.grid, cube);
        if (roots.empty() || !insidePlanet(*inventory.grid, layout, patch)) {
            return false;
        }
        const auto planes = patchPlanes(layout, patch, cube.centerMeters);
        for (const auto& root : roots) {
            if (!available(inventory, identity, root, cube, planes)) {
                return false;
            }
            touched[root].push_back({identity, index});
        }
    }
    // Stage both new and vacated roots. Unrelated parts never need reindexing.
    part.indexedRoots.clear();
    for (const auto& entry : touched) {
        part.indexedRoots.push_back(entry.first);
    }
    const auto previous = inventory.movingParts.find(identity);
    if (previous != inventory.movingParts.end()) {
        for (const auto& root : previous->second.indexedRoots) {
            touched.try_emplace(root);
        }
    }
    for (auto& [root, entries] : touched) {
        if (const auto current = inventory.partIndex.find(root); current != inventory.partIndex.end()) {
            for (const auto& entry : current->second) {
                if (entry.part != identity) {
                    entries.push_back(entry);
                }
            }
        }
        std::ranges::sort(entries);
    }
    // Allocate before publishing. The ordered index takes ownership of prepared nodes.
    inventory.movingParts.insert_or_assign(identity, std::move(part));
    for (const auto& entry : touched) {
        inventory.partIndex.erase(entry.first);
    }
    std::erase_if(touched, [](const auto& entry) {
        return entry.second.empty();
    });
    inventory.partIndex.merge(touched);
    return true;
}
} // namespace

bool transfer::attachPart(MaterialInventory& inventory, PartIdentity identity, MovingPart part) {
    if (!inventory.grid || inventory.movingParts.contains(identity) || !preparePart(inventory, part)) {
        return false;
    }
    return publish(inventory, identity, std::move(part));
}

bool assignPart(MaterialInventory& inventory, PartIdentity identity, MovingPart part) {
    if (!inventory.grid || inventory.movingParts.contains(identity) || !preparePart(inventory, part)) {
        return false;
    }
    auto next = inventory.nextIdentifier;
    for (auto& contribution : part.portions) {
        if (contribution.portion.identifier || next == std::numeric_limits<std::uint64_t>::max()) {
            return false;
        }
        contribution.portion.identifier = next++;
    }
    if (!publish(inventory, identity, std::move(part))) {
        return false;
    }
    inventory.nextIdentifier = next;
    return true;
}

bool placePart(MaterialInventory& inventory, PartIdentity identity, Vector3Double originMeters,
               Quaternion orientation) {
    const auto found = inventory.movingParts.find(identity);
    if (found == inventory.movingParts.end() || !inventory.grid) {
        return false;
    }
    auto part = found->second;
    part.layout.originMeters = originMeters;
    part.orientation = orientation;
    return publish(inventory, identity, std::move(part));
}
} // namespace derivean::world
