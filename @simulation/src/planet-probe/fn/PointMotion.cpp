#include "planet-probe/fn/PointMotion.hpp"
#include "insert-motion/fn/FaceMotion.hpp"
#include "planet-probe/fn/SilicateProfile.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::simulation::planet {
std::optional<PointMotion> pointMotion(const PlanetMaterials& materials, world::Vector3Double positionMeters) {
    const auto& inventory = *materials.inventory;
    const auto region = world::materialAtPoint(inventory, positionMeters);
    if (region.owners.size() != 1) {
        return {};
    }
    const auto& address = region.owners.front();
    const auto* root = std::get_if<world::VolumeAddress>(&address.owner);
    if (!root) {
        return {};
    }
    const auto& ocean = materials.magmaOcean;
    const auto layer = std::ranges::find(ocean.layers, root->root[2], &magma::MantleLayer::radialIndex);
    if (layer == ocean.layers.end()) {
        return {};
    }
    const auto view = world::materialAt(inventory, *root);
    const auto profile =
        silicateProfile(view, address.ordinal, layer->shell, ocean.referencePotentialTemperatureKelvin);
    if (!profile || !profile->storedDensityKilogramsPerCubicMeter) {
        return {};
    }
    const auto& balance = view.portions[address.ordinal].balance;
    double pressure = profile->pressurePascals;
    double density = *profile->storedDensityKilogramsPerCubicMeter;
    auto velocity =
        world::scaleVector(world::momentumKilogramMetersPerSecond(balance), 1. / world::massKilograms(balance));
    const auto layout = inventory.layouts.find(*root);
    if (layout != inventory.layouts.end() && std::ranges::find(layout->second.background.ordinals, address.ordinal) !=
                                                 layout->second.background.ordinals.end()) {
        for (const auto& insert : layout->second.inserts) {
            world::Vector3Double normal{};
            if (const auto* pulse = magma::inserts::pulseAt(insert, positionMeters, normal)) {
                pressure += pulse->pressureChangePascals;
                density += pulse->pressureChangePascals /
                           (pulse->soundSpeedMetersPerSecond * pulse->soundSpeedMetersPerSecond);
                velocity = world::addVectors(velocity, world::scaleVector(normal, pulse->normalSpeedMetersPerSecond));
            }
        }
    }
    return PointMotion{pressure, pressure - layer->shell.samplePressurePascals, world::computeVectorLength(velocity),
                       density};
}
} // namespace derivean::simulation::planet
