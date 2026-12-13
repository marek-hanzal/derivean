#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::world {

double portionSupportCubicMeters(const MaterialInventory& inventory, const PortionAddress& address) {
    const auto support = [&](const MaterialLayout& layout, double change = 0.) {
        const auto& volumes = layout.supportCubicMeters;
        const double volume = address.ordinal < volumes.size() ? volumes[address.ordinal] + change : 0.;
        return volume > 0. && std::isfinite(volume) ? volume : 0.;
    };
    if (const auto* body = std::get_if<PartIdentity>(&address.owner)) {
        const auto part = inventory.movingParts.find(*body);
        return part != inventory.movingParts.end() && address.ordinal < part->second.portions.size()
                   ? support(part->second.layout)
                   : 0.;
    }
    const auto& root = std::get<VolumeAddress>(address.owner);
    const auto view = materialAt(inventory, root);
    if (view.owner != root || address.ordinal >= view.portions.size()) {
        return 0.;
    }
    const auto layout = inventory.layouts.find(root);
    if (isAdvected(view.portions[address.ordinal])) {
        return view.portions[address.ordinal].transportedVolumeCubicMeters;
    }
    if (!address.ordinal && view.state == MaterialState::Separate && std::ranges::any_of(view.portions, isAdvected)) {
        const double volume = layout == inventory.layouts.end() ? volumeCubicMeters(*inventory.grid, root)
                                                                : layout->second.supportCubicMeters.at(0);
        double incoming = 0.;
        for (const auto& portion : view.portions.subspan(1)) {
            incoming += portion.transportedVolumeCubicMeters;
        }
        const double remaining = volume + surfaceVolumeChangeCubicMeters(inventory, root) - incoming;
        return remaining > 0. ? remaining : 0.;
    }
    if (layout != inventory.layouts.end()) {
        const auto& background = layout->second.background.ordinals;
        const double change = std::ranges::find(background, address.ordinal) == background.end()
                                  ? 0.
                                  : surfaceVolumeChangeCubicMeters(inventory, root);
        return support(layout->second, change);
    }
    return view.state == MaterialState::Single || view.state == MaterialState::Mixture
               ? volumeCubicMeters(*inventory.grid, root) + surfaceVolumeChangeCubicMeters(inventory, root)
               : 0.;
}

MaterialPortion portionAt(const MaterialInventory& inventory, const PortionAddress& address) {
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
