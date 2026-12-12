#include "world-body/fn/Ownership.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Volume.hpp"
#include <numeric>

namespace derivean::world {

const MaterialPortion& portionAt(const MaterialInventory& inventory, const PortionAddress& address) {
    if (const auto* body = std::get_if<PartIdentity>(&address.owner)) {
        return inventory.movingParts.at(*body).portions.at(address.ordinal).portion;
    }
    const auto& root = std::get<VolumeAddress>(address.owner);
    const auto view = materialAt(inventory, root);
    if (view.owner != root || address.ordinal >= view.portions.size()) {
        throw std::out_of_range("Unknown root portion");
    }
    return view.portions[address.ordinal];
}

const MaterialIdentity& identityAt(const MaterialInventory& inventory, const PortionAddress& address) {
    if (const auto* body = std::get_if<PartIdentity>(&address.owner)) {
        return inventory.movingParts.at(*body).portions.at(address.ordinal).identity;
    }
    return definitionAt(materialAt(inventory, std::get<VolumeAddress>(address.owner)), address.ordinal).identity;
}

MaterialFrame ownerFrame(const MaterialInventory& inventory, const MaterialOwner& owner) {
    if (const auto* body = std::get_if<PartIdentity>(&owner)) {
        const auto& layout = inventory.movingParts.at(*body).layout;
        return {layout.originMeters, layout.axes};
    }
    const auto& root = std::get<VolumeAddress>(owner);
    if (const auto found = inventory.layouts.find(root); found != inventory.layouts.end()) {
        return {found->second.originMeters, found->second.axes};
    }
    // A uniform root needs no stored pose. Use its panel axes at the parametric midpoint.
    if (!inventory.grid || !validAddress(*inventory.grid, root)) {
        throw std::out_of_range("Unknown material frame");
    }
    const auto& grid = *inventory.grid;
    const auto bounds = metricBounds(grid, root.block, volumeBounds(root));
    const auto middle = [&](unsigned axis) {
        return std::midpoint(bounds.lower[axis], bounds.upper[axis]);
    };
    Vector3Double center{middle(0), middle(1), middle(2)};
    if (root.block != centerBlock) {
        const auto [plane, sphere] = radialCoefficients(grid, middle(2));
        const auto ray = orientVector(root.block, middle(0), middle(1), 1.);
        center = scaleVector(ray, plane + sphere / computeVectorLength(ray));
    }
    return {center,
            {orientVector(root.block, 1, 0, 0), orientVector(root.block, 0, 1, 0), orientVector(root.block, 0, 0, 1)}};
}
} // namespace derivean::world
