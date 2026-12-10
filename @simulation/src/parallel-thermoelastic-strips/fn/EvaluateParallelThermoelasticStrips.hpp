#pragma once

#include "parallel-thermoelastic-strips/schema/ParallelThermoelasticStripLoad.hpp"

#include <numeric>

namespace derivean::simulation::parallelThermoelasticStrips {

// Equal widths and moduli over the common thickness. See docs/credits.md#solid-elasticity.
[[nodiscard]] constexpr ParallelThermoelasticStripLoad evaluateParallelThermoelasticStrips(
    double sharedSolidDepthMeters, double firstFreeStrain, double secondFreeStrain,
    double youngModulusPascals) noexcept {
    if (sharedSolidDepthMeters <= 0.0) {
        return {};
    }
    // Equal extension and zero net axial force give equal and opposite stresses.
    const double firstElasticStrain = 0.5 * (secondFreeStrain - firstFreeStrain);
    const double firstStressPascals = youngModulusPascals * firstElasticStrain;
    const double forcePerWidth = firstStressPascals * sharedSolidDepthMeters;
    return {sharedSolidDepthMeters, std::midpoint(firstFreeStrain, secondFreeStrain), firstStressPascals, forcePerWidth,
            0.5 * forcePerWidth * firstElasticStrain};
}

} // namespace derivean::simulation::parallelThermoelasticStrips
