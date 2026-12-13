#include "planet-probe/fn/PointMotion.hpp"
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
    return PointMotion{profile->pressurePascals, profile->pressurePascals - layer->shell.samplePressurePascals,
                       world::computeVectorLength(world::momentumKilogramMetersPerSecond(balance)) /
                           world::massKilograms(balance),
                       *profile->storedDensityKilogramsPerCubicMeter};
}
} // namespace derivean::simulation::planet
