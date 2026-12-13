#pragma once

#include "planet-probe/schema/SilicateProfile.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeSilicate(const SilicateProfile& profile) {
    nlohmann::json result{{"phaseBasis", "dry-peridotite-from-potential-enthalpy"},
                          {"shellSamplePressurePascals", profile.samplePressurePascals},
                          {"shellReferenceDensityKilogramsPerCubicMeter", profile.shellDensityKilogramsPerCubicMeter},
                          {"storedDensityKilogramsPerCubicMeter", nullptr},
                          {"fixedCrystalAssemblage", profile.fixedCrystalAssemblage},
                          {"extrapolatedLiquidPressure", profile.extrapolatedLiquidPressure},
                          {"dryDensityKilogramsPerCubicMeter", nullptr}};
    if (profile.dryDensityKilogramsPerCubicMeter) {
        result["dryDensityKilogramsPerCubicMeter"] = *profile.dryDensityKilogramsPerCubicMeter;
    }
    if (profile.storedDensityKilogramsPerCubicMeter) {
        result["storedDensityKilogramsPerCubicMeter"] = *profile.storedDensityKilogramsPerCubicMeter;
    }
    return result;
}

} // namespace derivean::simulation::planet
