#pragma once
#include "SpatialFixture.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include <stdexcept>

namespace derivean::simulation::test::parcel {
using namespace spatial;
constexpr PartIdentity holder{13, 2};
constexpr MetricCube source{{radius, 0., 0.}, axes, .125};
constexpr MetricCube destination{{0., 0., 0.}, {axes[1], axes[2], axes[0]}, .125};
constexpr MaterialMove lift{source, destination, {}, holder};
constexpr MaterialMove attach{destination, source, holder};
constexpr auto potential = [](Vector3Double from, Vector3Double to) {
    return 3. * (to.coordinateY - from.coordinateY);
};

inline MaterialInventory stocks() {
    auto inventory = stock();
    const auto geometry = intersectCube(*inventory.grid, {}, source).value();
    if (geometry.parts.size() != 2 || !assignMaterial(inventory, middle, {})) {
        throw std::runtime_error("Missing parcel geometry");
    }
    for (const auto& part : geometry.parts) {
        const auto mass = volumeCubicMeters(*inventory.grid, part.address) * 2000.;
        auto entry = portion(part.address, mass, 3. * mass, part.address == geometry.parts.front().address);
        if (!assignMaterial(inventory, part.address, std::array{entry})) {
            throw std::runtime_error("Missing source");
        }
    }
    return inventory;
}

} // namespace derivean::simulation::test::parcel
