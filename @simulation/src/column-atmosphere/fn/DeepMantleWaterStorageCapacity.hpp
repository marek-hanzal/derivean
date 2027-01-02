#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {

// Temperature- and mantle-mass-dependent deep-mantle and transition-zone nominally anhydrous mineral water storage
// capacity inaccessible to shallow upper-mantle MORB/arc degassing (Dong, Fischer, Stixrude & Lithgow-Bertelloni 2021,
// AGU Advances 2:e2020AV000323; Bolfan-Casanova 2005, Mineral. Mag. 69(3):229-257; Hirschmann 2006, 2018).
[[nodiscard]] inline double computeDeepMantleInaccessibleWaterStorageMassKilograms(
    double totalMantleMassKilograms, double totalWaterMassKilograms, double meanMantleTemperatureKelvin) noexcept {
    if (!(totalMantleMassKilograms > 0.0) || !(totalWaterMassKilograms > 0.0)) {
        return 0.0;
    }
    const double temperatureOffsetKelvin =
        (std::isfinite(meanMantleTemperatureKelvin) ? meanMantleTemperatureKelvin
                                                    : deepMantleWaterStorageReferenceTemperatureKelvin) -
        deepMantleWaterStorageReferenceTemperatureKelvin;
    const double scaledTemperatureExponent =
        std::clamp(temperatureOffsetKelvin / deepMantleWaterStorageTemperatureScaleKelvin,
                   deepMantleWaterStorageMinimumCoolingExponent, deepMantleWaterStorageMaximumHeatingExponent);
    const double mineralStorageCapacityMassKilograms =
        totalMantleMassKilograms * deepMantleReferenceWaterStorageMassFraction * std::exp(-scaledTemperatureExponent);
    const double bulkPartitionCeilingMassKilograms = totalWaterMassKilograms * deepMantleWaterRetentionFraction;
    return std::clamp(std::min(mineralStorageCapacityMassKilograms, bulkPartitionCeilingMassKilograms), 0.0,
                      totalWaterMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
