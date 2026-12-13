#include "world-archive/fn/ValidateInventory.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/PatchGeometry.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-strata/fn/Strata.hpp"
#include "world-transfer/fn/InsertSupport.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-volume/fn/Partition.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world::archive {
namespace {
void checkPortion(const MaterialInventory& inventory, RecordedOwners& owners, const MaterialPortion& portion,
                  const MaterialIdentity& identity) {
    require(portion.identifier && portion.identifier < inventory.nextIdentifier && validPortion(inventory, portion),
            "Invalid checkpoint portion");
    const auto previous = owners.historical.find(portion.identifier);
    require(previous == owners.historical.end() ||
                (previous->second.first == identity && previous->second.second == portion.composition),
            "Checkpoint stock changed material or composition");
    owners.live.push_back(portion.identifier);
}

void checkLayout(const MaterialLayout& layout, std::size_t count) {
    const auto check = [&](const MaterialFill& fill) {
        require(validFill(fill, count, MaterialState::Separate), "Invalid checkpoint fill");
    };
    check(layout.background);
    for (const auto& patch : layout.patches) {
        check(patch.fill);
        check(patch.other);
    }
    for (const auto& insert : layout.inserts) {
        check(insert.fill);
        check(insert.other);
        for (const auto& pulse : insert.outgoing) {
            require(
                !insert.fill.ordinals.empty() && pulse.innerMeters >= 0. && pulse.outerMeters > pulse.innerMeters &&
                    std::isfinite(pulse.outerMeters) && pulse.soundSpeedMetersPerSecond > 0. &&
                    std::isfinite(pulse.soundSpeedMetersPerSecond) && std::isfinite(pulse.normalSpeedMetersPerSecond) &&
                    std::isfinite(pulse.pressureChangePascals) && pulse.kineticEnergy >= 0 &&
                    pulse.reachMeters >= pulse.outerMeters && std::isfinite(pulse.reachMeters) &&
                    std::isfinite(computeVectorLengthSquared(pulse.originMeters)) &&
                    std::abs(computeVectorLengthSquared(pulse.normal) - 1.) < 1.e-12 && pulse.planes.size() >= 4 &&
                    std::ranges::all_of(pulse.planes,
                                        [](const auto& plane) {
                                            return std::abs(computeVectorLengthSquared(plane.normal) - 1.) < 1.e-12 &&
                                                   std::isfinite(plane.distanceMeters);
                                        }) &&
                    std::ranges::all_of(pulse.cuts,
                                        [](const auto& cut) {
                                            return std::isfinite(computeVectorLengthSquared(cut.center)) &&
                                                   std::isfinite(cut.residual);
                                        }) &&
                    pulseVolumeCubicMeters(pulse) > 0.,
                "Invalid outgoing motion");
        }
    }
    require(layout.supportCubicMeters.size() == count && std::ranges::all_of(layout.supportCubicMeters,
                                                                             [](double volume) {
                                                                                 return volume > 0. &&
                                                                                        std::isfinite(volume);
                                                                             }),
            "Invalid checkpoint support");
}
} // namespace

void validateBlock(const MaterialInventory& inventory, const MaterialBlock& block, RecordedOwners& owners) {
    const auto width = inventory.grid->panelWidth;
    require(block.ranges.size() == width * width, "Wrong checkpoint block width");
    for (auto index : block.palette) {
        require(index < inventory.definitions.size(), "Unknown checkpoint palette entry");
    }
    std::visit(
        [&](const auto& codes) {
            require(codes.size() == block.portions.size(), "Missing checkpoint codes");
            for (auto code : codes) {
                require(code > 0 && code <= block.palette.size(), "Invalid checkpoint code");
            }
        },
        block.codes);
    const MaterialView contents{.portions = block.portions, .block = &block, .inventory = &inventory};
    for (std::size_t index = 0; index < block.portions.size(); ++index) {
        checkPortion(inventory, owners, block.portions[index], definitionAt(contents, index).identity);
    }
    std::vector<std::uint8_t> assigned(block.portions.size());
    std::size_t covered = 0;
    for (const auto& range : block.ranges) {
        const auto count = range.count;
        const bool valid = count == 0 ? range.state == MaterialState::Unavailable || range.state == MaterialState::Empty
                           : count == 1
                               ? range.state == MaterialState::Single
                               : range.state == MaterialState::Mixture || range.state == MaterialState::Separate;
        require(valid && range.first <= assigned.size() && count <= assigned.size() - range.first,
                "Invalid checkpoint range");
        for (auto index = range.first; index < range.first + count; ++index) {
            require(!assigned[index], "Overlapping checkpoint ranges");
            require(index == range.first || block.portions[index].throughSide == 6, "Invalid replacement host");
            require(block.portions[index].entrySide == 6 ||
                        (index != range.first && range.state == MaterialState::Separate),
                    "Invalid transported stock");
            assigned[index] = 1;
        }
        covered += count;
    }
    require(covered == assigned.size(), "Orphaned checkpoint portions");
}

RecordedOwners recordOwners(const MaterialInventory& inventory) {
    require(validSurfaceDisplacements(inventory), "Invalid surface or basal displacement field");
    RecordedOwners owners;
    const auto& grid = *inventory.grid;
    require(
        inventory.nextIdentifier &&
            makeInventory(inventory.grid, inventory.definitions, inventory.compositions, inventory.events).has_value(),
        "Invalid checkpoint catalog");
    const auto known = [&](const MaterialIdentity& identity) {
        require(std::ranges::find(inventory.definitions, identity, &MaterialDefinition::identity) !=
                    inventory.definitions.end(),
                "Unknown material identity");
    };
    const auto record = [&](std::uint64_t identifier, const MaterialIdentity& material, std::size_t composition) {
        known(material);
        require(identifier && identifier < inventory.nextIdentifier && composition < inventory.compositions.size(),
                "Invalid historical stock");
        const auto [entry, added] = owners.historical.try_emplace(identifier, material, composition);
        require(added || (entry->second.first == material && entry->second.second == composition),
                "Conflicting material history");
    };
    for (const auto& event : inventory.history) {
        record(event.sourceIdentifier, event.material, event.composition);
        record(event.recipientIdentifier, event.recipientMaterial, event.recipientComposition);
        require(event.originEvent < inventory.events.size() && validAddress(grid, event.origin) &&
                    event.amount.mass >= 0 && event.acousticKineticEnergy >= 0 &&
                    (!event.amount.mass ||
                     (event.material == event.recipientMaterial && event.composition == event.recipientComposition)),
                "Invalid checkpoint history");
    }
    for (const auto& [identity, part] : inventory.movingParts) {
        checkLayout(part.layout, part.portions.size());
        for (const auto& contribution : part.portions) {
            checkPortion(inventory, owners, contribution.portion, contribution.identity);
            known(contribution.identity);
        }
        require(!part.indexedRoots.empty(), "Unindexed moving owner");
        for (const auto& root : part.indexedRoots) {
            const auto entries = inventory.partIndex.find(root);
            require(entries != inventory.partIndex.end() &&
                        std::ranges::find(entries->second, identity, &PartPatchAddress::part) != entries->second.end(),
                    "Missing moving owner index");
        }
    }
    for (const auto& [root, entries] : inventory.partIndex) {
        require(validAddress(grid, root), "Invalid moving owner address");
        for (const auto& entry : entries) {
            require(inventory.movingParts.contains(entry.part), "Missing moving owner");
            const auto& part = inventory.movingParts.at(entry.part);
            require(entry.patch < part.layout.patches.size() &&
                        std::ranges::find(part.indexedRoots, root) != part.indexedRoots.end(),
                    "Invalid moving owner reference");
        }
    }
    return owners;
}

void validateMetadata(const MaterialInventory& inventory, RecordedOwners& owners) {
    std::ranges::sort(owners.live);
    require(std::ranges::adjacent_find(owners.live) == owners.live.end(), "Duplicate checkpoint stock");
    const auto& grid = *inventory.grid;
    require(validPartition(grid, inventory.partition), "Invalid checkpoint subdivision");
    require(validUnderthrusts(inventory), "Invalid checkpoint underthrusts");
    require(validMagma(inventory), "Invalid checkpoint magma");
    for (const auto& [route, residual] : inventory.massResiduals) {
        require(surfaceSide(grid, route.first) && surfaceSide(grid, route.second) && route.first != route.second &&
                    std::abs(residual) <= std::ldexp(.5, -massFractionBits),
                "Invalid face mass residual");
    }
    for (const auto& [root, layout] : inventory.layouts) {
        const auto view = materialAt(inventory, root);
        require(view.state != MaterialState::Unavailable && root == view.owner, "Missing layout owner");
        checkLayout(layout, view.portions.size());
        require(validInsertSupports(inventory, root, layout) && strataClearOfInserts(view),
                "Stored insert no longer fits its material support");
    }
    for (const auto& [route, balance] : inventory.remainders) {
        const auto valid = [&](const PortionAddress& address) {
            const auto* root = std::get_if<VolumeAddress>(&address.owner);
            if (!root) {
                return false;
            }
            const auto view = materialAt(inventory, *root);
            return view.owner == *root && address.ordinal < view.portions.size();
        };
        require(!balance.mass && valid(route.source) && valid(route.recipient) &&
                    identityAt(inventory, route.source) == identityAt(inventory, route.recipient) &&
                    portionAt(inventory, route.source).composition == portionAt(inventory, route.recipient).composition,
                "Invalid stock remainder");
    }
    for (const auto& [face, balance] : inventory.faceContinuation.remainders) {
        require(!balance.mass && std::ranges::binary_search(owners.live, face.source) &&
                    std::ranges::binary_search(owners.live, face.recipient),
                "Invalid contact remainder");
    }
    for (const auto& [identifier, outlet] : inventory.faceContinuation.nextOutlet) {
        require(std::ranges::binary_search(owners.live, identifier), "Missing face outlet owner");
    }
}
} // namespace derivean::world::archive
