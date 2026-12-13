#include "insert-motion/fn/Geometry.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include "world-voxel/fn/IntersectCube.hpp"
#include <algorithm>
#include <set>

namespace derivean::simulation::magma::inserts {
namespace {
std::optional<std::size_t> addPortion(InsertSystem& system, const world::MaterialInventory& inventory,
                                      const MagmaOcean& ocean, const world::VolumeAddress& root,
                                      const world::MaterialFill& fill) {
    if (fill.ordinals.size() != 1 || fill.poreHost || root.block == world::centerBlock) {
        return {};
    }
    const world::PortionAddress address{root, fill.ordinals.front()};
    const auto found = std::ranges::find(system.portions, address, &InsertPortion::address);
    if (found != system.portions.end()) {
        return found - system.portions.begin();
    }
    const double volume = world::portionSupportCubicMeters(inventory, address);
    const auto layer = std::ranges::find(ocean.layers, root.root[2], &MantleLayer::radialIndex);
    if (!(volume > 0.) || layer == ocean.layers.end() ||
        world::identityAt(inventory, address) != retainedSilicateIdentity()) {
        return {};
    }
    const auto stock = world::portionAt(inventory, address);
    if (!world::validPortion(inventory, stock)) {
        return {};
    }
    const auto fractions = silicateFractions(inventory.compositions[stock.composition]);
    if (!fractions) {
        return {};
    }
    system.portions.push_back({address, stock.balance, volume, formationOffset(*fractions), &layer->shell});
    return system.portions.size() - 1;
}

const world::VolumeAddress& rootOf(const InsertPortion& portion) {
    return std::get<world::VolumeAddress>(portion.address.owner);
}

} // namespace

std::optional<InsertSystem> collect(const world::MaterialInventory& inventory, const MagmaOcean& ocean) {
    InsertSystem system;
    std::set<std::size_t> occupied;
    for (const auto& [root, layout] : inventory.layouts) {
        for (std::size_t index = 0; index < layout.inserts.size(); ++index) {
            const auto& insert = layout.inserts[index];
            if (insert.fill.ordinals.empty() && insert.other.ordinals.empty()) {
                continue;
            }
            const auto host = addPortion(system, inventory, ocean, root, layout.background);
            if (!host || !layout.patches.empty() || inventory.partIndex.contains(root)) {
                return {};
            }
            auto body = std::ranges::find_if(system.bodies, [&](const InsertBody& other) {
                return world::transfer::sameSite(other.cube, insert.cube);
            });
            if (body == system.bodies.end()) {
                system.bodies.push_back({insert.cube, insert.cut});
                body = std::prev(system.bodies.end());
            } else if (body->cut || insert.cut) {
                return {}; // A carried interface combined with a second root needs more than one deformation.
            }
            const auto attach = [&](const world::MaterialFill& fill, bool other) {
                const auto stock = addPortion(system, inventory, ocean, root, fill);
                if (!stock || stock == host || !occupied.insert(*stock).second) {
                    return false;
                }
                body->contacts.push_back({*stock, *host, index, other});
                return true;
            };
            if (!attach(insert.fill, false) ||
                (insert.cut ? !attach(insert.other, true) : !insert.other.ordinals.empty())) {
                return {};
            }
        }
    }
    return system;
}

std::optional<double> clippedVolume(const world::WorldGrid& grid, const InsertBody& body, const InsertPortion& portion,
                                    const InsertContact& contact) {
    const auto& cube = body.cube;
    if (body.contacts.size() == 1) {
        return cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    }
    if (body.cut) {
        auto cut = *body.cut;
        if (contact.otherSide) {
            cut.inside = !cut.inside;
        }
        const auto moments = world::cutMoments(cut, cube.edgeMeters);
        return moments ? std::optional{moments->volumeCubicMeters} : std::nullopt;
    }
    return world::intersection::windowVolume(world::intersection::cellWindow(grid, cube, rootOf(portion)), cube);
}

bool compatible(const world::MaterialInventory& inventory, const InsertSystem& system) {
    for (const auto& body : system.bodies) {
        const auto& cube = body.cube;
        const auto geometry = world::intersectCube(*inventory.grid, {}, cube);
        if (!geometry || geometry->outsideCubicMeters ||
            geometry->parts.size() != (body.cut ? 1 : body.contacts.size())) {
            return false;
        }
        const auto parts = world::materialParts(inventory, cube, geometry->parts);
        if (!parts || parts->size() != geometry->parts.size()) {
            return false;
        }
        for (const auto& contact : body.contacts) {
            const auto& stock = system.portions[contact.stock];
            const auto& root = rootOf(stock);
            const auto part = std::ranges::find(*parts, root, &world::VoxelPart::address);
            const auto volume = clippedVolume(*inventory.grid, body, stock, contact);
            if (part == parts->end() || !volume ||
                (!body.cut && std::abs(part->volumeCubicMeters - *volume) > 1.e-9 * *volume) || !(*volume > 0.) ||
                std::abs(stock.supportCubicMeters - *volume) > 1.e-9 * *volume) {
                return false;
            }
            for (const auto& other : inventory.layouts.at(root).inserts) {
                if (other.fill.ordinals.empty() && world::transfer::overlaps(other.cube, cube)) {
                    return false;
                }
            }
        }
        for (const auto& other : system.bodies) {
            if (&other == &body) {
                break;
            }
            if (world::transfer::overlaps(other.cube, cube)) {
                return false;
            }
        }
    }
    return true;
}

void publish(world::MaterialInventory& inventory, const InsertSystem& system) {
    for (const auto& portion : system.portions) {
        const auto& root = rootOf(portion);
        const auto first = world::materialAt(inventory, root).first;
        auto& block = world::writableBlock(inventory, root);
        block.portions[first + portion.address.ordinal].balance = portion.balance;
        // The layout stores reference supports. Add only the local sweep,
        // keeping the surface displacement in its own column field.
        const double change = portion.supportCubicMeters - world::portionSupportCubicMeters(inventory, portion.address);
        inventory.layouts.at(root).supportCubicMeters[portion.address.ordinal] += change;
    }
    for (const auto& body : system.bodies) {
        for (const auto& contact : body.contacts) {
            const auto& root = rootOf(system.portions[contact.stock]);
            auto& insert = inventory.layouts.at(root).inserts.at(contact.layoutIndex);
            insert.cube = body.cube;
            insert.cut = body.cut;
        }
    }
}
} // namespace derivean::simulation::magma::inserts
