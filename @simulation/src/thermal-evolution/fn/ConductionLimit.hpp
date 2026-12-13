#pragma once

#include "magma-outlet/fn/MagmaOutlets.hpp"
#include "silicate-thermal/constant/SilicateEnergy.hpp"
#include "thermal-contact/schema/ThermalContact.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::planet {

[[nodiscard]] inline std::vector<double> conductionRequirements(const SilicateColumnState& columns,
                                                                std::span<const ThermalContact> contacts) {
    std::vector<double> conductance(columns.massKilograms.size());
    for (const auto& face : contacts) {
        const double value = columns.conductivityWattsPerMeterKelvin * face.areaOverDistanceMeters;
        // Assembly has checked all off-diagonal weights. Each row
        // loses only its own share of the reconstructed face sample.
        conductance[face.first] += value * (1. - face.firstFraction);
        conductance[face.second] += value * (1. - face.secondFraction);
    }
    // A convex temperature update at the largest step. Latent heat can
    // only increase the heat capacity above the sensible contribution.
    const double longest = thermalIntervalSeconds(chronology::planetGenerationEnd);
    for (double& value : conductance) {
        value *= longest;
    }
    return conductance;
}

[[nodiscard]] inline bool prepareConduction(SilicateColumnState& columns, const world::MagmaInventory& magma,
                                            std::span<const ThermalContact> contacts,
                                            std::vector<double>& requiredJoulesPerKelvin) {
    // One workspace spans a single grid with fixed contact geometry and conductivity.
    if (requiredJoulesPerKelvin.empty()) {
        requiredJoulesPerKelvin = conductionRequirements(columns, contacts);
    }
    // Held liquid contributes neither conduction nor heat capacity to the bulk.
    if (requiredJoulesPerKelvin.size() != columns.massKilograms.size() || !reserveMagmaOutlets(columns, magma)) {
        return false;
    }
    for (std::size_t index = 0; index < requiredJoulesPerKelvin.size(); ++index) {
        if (!(requiredJoulesPerKelvin[index] <=
              columns.massKilograms[index] * silicateHeatCapacityJoulesPerKilogramKelvin)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
