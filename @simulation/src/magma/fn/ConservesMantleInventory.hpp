#pragma once

#include "impact/schema/ImpactBudget.hpp"
#include "magma/schema/MagmaOcean.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::magma {

// Anchor every sealed-mantle balance to assembly so successive ticks
// cannot spend the rounding tolerance repeatedly.
inline bool conservesMantleInventory(const MagmaOcean& ocean, const chemistry::ElementMasses& elements,
                                     const impact::ImpactBudget& budget) noexcept {
    const double mantleMass = std::accumulate(elements.begin(), elements.end(), 0.0);
    constexpr double relativeTolerance = 1.0e-11;
    for (std::size_t element = 0; element < elements.size(); ++element) {
        if (!(std::abs(ocean.elements[element] - elements[element]) <= relativeTolerance * elements[element])) {
            return false;
        }
    }
    // Enthalpy can cross zero. Check the positive deposited energy instead.
    const double deposited = ocean.enthalpyJoules - mantleMass * budget.inheritedEnthalpyJoulesPerKilogram;
    return std::abs(ocean.silicateMassKilograms / mantleMass - 1.0) <= relativeTolerance &&
           std::abs(deposited / budget.mantleHeatingJoules - 1.0) <= relativeTolerance &&
           std::isfinite(ocean.meanPotentialTemperatureKelvin);
}

} // namespace derivean::simulation::magma
