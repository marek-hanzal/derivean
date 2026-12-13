#pragma once

#include "atmosphere/fn/ExchangeTotals.hpp"
#include "impact/schema/ImpactBudget.hpp"
#include "magma/schema/MagmaOcean.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::magma {

// Energy stays anchored to the original impact across saves and material transfers.
inline bool conservesHeating(const MagmaOcean& ocean, const impact::ImpactBudget& budget,
                             const atmosphere::InitialAtmosphere& gas) noexcept {
    // Enthalpy can cross zero. Check the positive deposited energy instead.
    const double inherited = (ocean.silicateMassKilograms + atmosphere::massFromRockKilograms(gas)) *
                             budget.inheritedEnthalpyJoulesPerKilogram;
    const double deposited = ocean.internalEnergyJoules - ocean.assemblyReferenceChangeJoules -
                             ocean.mechanicalChangeJoules + atmosphere::energyFromRockJoules(gas) - inherited;
    return std::abs(deposited / budget.mantleHeatingJoules - 1.0) <= 1.e-11;
}

inline bool conservesMantleInventory(const MagmaOcean& ocean, const chemistry::ElementMasses& elements) noexcept {
    const double mantleMass = std::accumulate(elements.begin(), elements.end(), 0.0);
    constexpr double relativeTolerance = 1.0e-11;
    for (std::size_t element = 0; element < elements.size(); ++element) {
        if (!(std::abs(ocean.elements[element] - elements[element]) <= relativeTolerance * elements[element])) {
            return false;
        }
    }
    return std::abs(ocean.silicateMassKilograms / mantleMass - 1.0) <= relativeTolerance &&
           std::isfinite(ocean.meanPotentialTemperatureKelvin);
}

} // namespace derivean::simulation::magma
