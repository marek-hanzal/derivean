#pragma once

#include "planet-material/constant/InitialEnergy.hpp"
#include "planet-material/fn/InitialInventory.hpp"

#include <cmath>

namespace derivean::simulation::planet {

// Only a known pure end member has an initial reference in this scenario.
[[nodiscard]] inline std::optional<double> specificEnergyDeviation(const world::MaterialIdentity& identity,
                                                                    double specificEnergyJoulesPerKilogram) {
    const auto catalog = initialMaterialCatalog();
    for (std::size_t index = 0; index < initialSpecificEnergyJoulesPerKilogram.size(); ++index) {
        if (catalog[index].identity == identity && std::isfinite(specificEnergyJoulesPerKilogram)) {
            return specificEnergyJoulesPerKilogram - initialSpecificEnergyJoulesPerKilogram[index];
        }
    }
    return {};
}

} // namespace derivean::simulation::planet
